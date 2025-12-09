using Flux, Plots, DataInterpolations, Symbolics
using BSON: @save, @load
using DifferentialEquations, DiffEqSensitivity
using LinearAlgebra, ToeplitzMatrices, MAT, LaTeXStrings

# spatial semi-discretisation
Np = 10
Na = Nc = 5
Ns = 15

include("uti_cheb.jl")
include("para_M50.jl")
include("init_M50.jl")
include("build_myf_DDROM.jl")
include("build_V_DDROM.jl")
include("build_plp_DDROM.jl")
include("build_cc_DDROM.jl")

# UDDS testing current
#############################################################################
Cap_nor = 5 #nominal capacity of M50
tspan = (0.0, 800)
ts = collect(LinRange(0,tspan[end],800))

file = matopen("UDDS.mat")
control = read(file, "CADC")[1:800] .* Cap_nor/As
close(file)

P_interp = CubicSpline(control,ts)
Cur(t) = P_interp(t)

# plot testing current
ts2 = collect(LinRange(0,tspan[end],8000))
plot(ts2,Cur.(ts2) ./Cap_nor*As,
    color=:black,bottom_margin=5Plots.mm,
    xlabel="Time [s]",
    ylabel="C-rate [-]",
    title = "Testing current",
    legend = false,
    left_margin = 5Plots.mm, right_margin = 15Plots.mm,
    linewidth=1)

############################################################################
# initial condition
SOC = 0.9 # testing SOC
y0 = y0_init0_pet(SOC); y0[y0.>900].=1;

myf = eval(build_myf_DDROM)

V_DDROM = eval(build_V_DDROM)
plp_DDROM = eval(build_plp_DDROM)
cc_DDROM = eval(build_cc_DDROM)

#initial terminal voltage
print(V_DDROM(y0))

#initial plating potential
print(plp_DDROM(y0))

#initial voltage at current collector
print(cc_DDROM(y0))

#############################################################################

# physics-based recurrent unit
#############################################################################
Nf = (Np-1)*(Nc+1) + (Np-1)*(Na+1) + Nc+Na+Ns-3 #DDROM model order
N_state = Nf + (Na+1+Nc+1) + 2 #P2D model order
N_alg = (Na+1+Nc+1) + 2

nj3 = [collect(Nf+1 : Nf+1+Nc); N_state-1]
nj1 = [collect(Nf+2+Nc : Nf+2+Nc+Na); N_state]
nus3 = collect(1 : (Np-1)*(Nc+1))
nus1 = collect(nus3[end]+1 : (Np-1)*(Na+1) + nus3[end])

nnus = vcat([([1] .+ i*(Np-1))[:] for i in 0:Nc]...)
nus3 = nus3[nnus]
nus1 = nus1[nnus]
nCe = collect(nus1[end] +1 : nus1[end] + Nc+Ns+Na-3)
n3 = vcat(nus3,nCe)
n1 = vcat(nus1,nCe)

function get_NN(nCe, nus3, nj3, nus1, nj1)
    Nj3 = length(vcat(nCe,nus3)) + 1
    node = Nj3
    dgdt3 = Chain(x -> x,
                  Dense(Nj3, node, gelu),
                  Dense(node, node, gelu),
                  Dense(node, node, gelu),
                  Dense(node, node, gelu),
                  Dense(node, length(nj3)-1))

    p3, re3 = Flux.destructure(dgdt3);

    Nj1 = length(vcat(nCe,nus1)) + 1
    node = Nj1
    dgdt1 = Chain(x -> x,
                  Dense(Nj1, node, gelu),
                  Dense(node, node, gelu),
                  Dense(node, node, gelu),
                  Dense(node, node, gelu),
                  Dense(node, length(nj1)-1))

    p1, re1 = Flux.destructure(dgdt1);

    p = [p3;p1]
    np3 = 1:length(p3)
    np1 = length(p3)+1 : length(p)
    return re3, re1, p, np3, np1
end
(re3, re1, p, np3, np1) = get_NN(nCe, nus3, nj3, nus1, nj1);
@load "DDROM.bson" p_dd

function dudt!(du,u,p,t)
    jj3 = re3(p[np3])(vcat(u[n3],Cur(t)))
    jj1 = re1(p[np1])(vcat(u[n1],Cur(t)))
    du .= myf(vcat(u, vcat(jj3,jj1)))
   return du
end

prob = ODEProblem(dudt!, y0[1:Nf], tspan, p_dd)
sense = BacksolveAdjoint(checkpointing=true; autojacvec=ZygoteVJP())
ode_solver = Rodas4(autodiff=false)

function predict_re_ode(p, sample)
    _prob = remake(prob, p=p)
    pre = solve(_prob, ode_solver, saveat=ts[1:sample], sensalg=sense,
        kwargshandle=KeywordArgSilent, maxiters = 1e5)
    # if pre.retcode != success
    #     return Array(pre)
    # end
    alg3 = vcat([re3(p[np3])(vcat(pre[n3,i], Cur.(ts[i])))' for i in 1:sample]...)
    alg1 = vcat([re1(p[np1])(vcat(pre[n1,i], Cur.(ts[i])))' for i in 1:sample]...)
    return vcat(Array(pre), alg3',alg1')
end

pred = predict_re_ode(p_dd, length(ts))

# post-processing
#############################################################################
V = hcat([V_DDROM(vcat(pred[:,i],ts[i]))
   for i in 1:size(pred)[2]]...)

V2 = hcat([cc_DDROM(vcat(pred[:,i],ts[i]))
  for i in 1:size(pred)[2]]...)

phi_pl = hcat([plp_DDROM(vcat(pred[:,i],V2[:,i],ts[i]))
 for i in 1:size(pred)[2]]...)

plot(ts,V',
     color=:black,bottom_margin=5Plots.mm,
     xlabel="Time [s]",
     ylabel="Terminal voltage [V]",
     title = "DDROM",
     legend = false,
     left_margin = 5Plots.mm, right_margin = 15Plots.mm,
     linewidth=1)

plot(ts,phi_pl',
     color=:black,bottom_margin=5Plots.mm,
     xlabel="Time [s]",
     ylabel="plating potential [V]",
     title = "DDROM",
     legend = false,
     left_margin = 5Plots.mm, right_margin = 15Plots.mm,
     linewidth=1)
