function [dt, t_new] = Setdt_Nvt(CFL,vmax,E1_ht,E2_ht,E3_ht,h_mesh,N_mesh,t_now,T)

    dt = 0.01;

    if t_now + dt > T
        dt = T - t_now;
    end

    t_new = t_now + dt;

end