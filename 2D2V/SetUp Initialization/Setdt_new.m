function [dt, t_new, CFL, base_rel_eps] = Setdt_new(CFL,CFL_min,CFL_max,ep_min,ep_max,vmax,E1_ht,E2_ht,E3_ht,h_mesh,N_mesh,t_now,T,ratio)

    E1_aver = norm(E1_ht)/sqrt(N_mesh(1)*N_mesh(3)*N_mesh(5));
    E2_aver = norm(E2_ht)/sqrt(N_mesh(1)*N_mesh(3)*N_mesh(5));
    E3_aver = norm(E3_ht)/sqrt(N_mesh(1)*N_mesh(3)*N_mesh(5));



    if ratio > 1.5
        f_ratio = 1+0.5*(1.5 - ratio);
        CFL = f_ratio*CFL;
        if CFL < CFL_min
            CFL = 0.1;
        end
    elseif ratio <= 1.5
        f_ratio = 1-0.5*(ratio-1.5);
        CFL = f_ratio*CFL;
        if CFL > CFL_max
            CFL = 30.;
        end
    end

    % base_rel_eps = ep_min + exp(-log(10000)*(CFL - CFL_min)/(CFL_max - CFL_min))*(ep_max - ep_min);

    dt = CFL/(vmax/h_mesh(1)+vmax/h_mesh(3)+vmax/h_mesh(5)+E1_aver/h_mesh(2)+E2_aver/h_mesh(4)+E3_aver/h_mesh(6));

    % dt = CFL * min([h_mesh(1)/vmax; h_mesh(3)/vmax; h_mesh(5)/vmax; h_mesh(2)/E1_aver; h_mesh(4)/E2_aver; h_mesh(6)/E3_aver]);

    % E1_aver = norm(E1_ht)/(N_mesh(3)^2);
    % E2_aver = norm(E2_ht)/(N_mesh(4)^2);
    % dt = CFL/(vmax/h_mesh(1)+vmax/h_mesh(2)+E1_aver/h_mesh(3)+ E2_aver/h_mesh(4));

    if t_now + dt > T
        dt = T - t_now;
    end

    t_new = t_now + dt;

end