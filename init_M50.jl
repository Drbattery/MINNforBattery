function y0_init0_pet(ini_SOC)

    x1_init = ini_SOC * (x1_soc1-x1_soc0) + x1_soc0
    y3_init = ini_SOC * (y3_soc1-y3_soc0) + y3_soc0

    cs1 = cs1_max*x1_init;   # Initial anode concentration
    cs3 = cs3_max*y3_init;   # Initial cathode concentration

    # Transformed solid concentration u = rc
    us30 = Array{Float64,2}(undef, Np-1, Nc+1);
    us10 = Array{Float64,2}(undef, Np-1, Na+1);

    for i=1:Nc+1
        us30[:,i] = cs3.*xr[2:Np]*Rs3;
    end

    for i=1:Na+1
        us10[:,i] = cs1.*xr[2:Np]*Rs1;
    end

    # Initial electrolyte concentration and potential
    Ce10 = Ce_init*ones(Na-1,1);
    Ce20 = Ce_init*ones(Ns-1,1);
    Ce30 = Ce_init*ones(Nc-1,1);

    # Initial solid potential
    U1,U3 = get_OCP(x1_init,y3_init);

    j30 = -Cur(1)/L3*ones(Nc+1)/F;         # at cathode
    j10 =  Cur(1)/L1*ones(Na+1)/F;         # at anode

    phiscc30 = U3[1]; phiscc10 = U1[1];

    #Integral reformulation algebraic variables
    y0 = [us30[:];us10[:];Ce30;Ce20;Ce10;j30;j10;phiscc30;phiscc10];
    return y0[:]
end

function get_OCP(x1,x3)
    # ANODE (Graphite)
    V1  =  1.97938*2.7182818284*exp(-39.3631*x1) + 0.2482 -
        0.0909*tanh(29.8538*(x1 - 0.1234)) - 0.04478*tanh(14.9159*(x1 - 0.2769)) -
        0.0205*tanh(30.4444*(x1 - 0.6103))

    # CATHODE (NMC111)
    # Open-circuit potential at reference temperature 25dC
    V3 = -0.8090*x3 + 4.4875 - 0.0428*tanh(18.5138*(x3 - 0.5542)) -
        17.7326*tanh(15.7890*(x3 - 0.3117)) + 17.5842*tanh(15.9308*(x3 - 0.3120))

    return V1, V3
end
