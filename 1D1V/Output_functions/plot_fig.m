function [] = plot_fig(run_dir, test_, cfg, grid_, diag, hist)

if test_.type_num == 1

    figure;
    [X, V] = meshgrid(grid_.x,grid_.v);
    [C, h] = contourf(X,V,full_svd(hist.buf(hist.head).f)',100,'Linewidth',2);
    set(h,'LineColor','none');
    colormap(jet);
    colorbar;
    xlabel('$x$','Interpreter','latex','FontSize',20)
    ylabel('$v$','Interpreter','latex','FontSize',20)
    set(gca,'FontSize',20);
    print(gcf,fullfile(run_dir, cfg.prob_name+'_contour'),'-djpeg','-r300');
    
    figure;
    semilogy(diag.t(1:diag.k),diag.E_energy(1:diag.k),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Electric energy','Interpreter','latex','FontSize',20);
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_electric_energy'),'-djpeg','-r300');
    
    figure;
    plot(diag.t(1:diag.k),diag.rank_SVD(1:diag.k),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Rank','Interpreter','latex','FontSize',20);
    axis([diag.t(1) diag.t(diag.k) 0 min(size(V))]);
    % legend('SVD rank','Interpreter','latex','Fontsize',20,'location','northeast')
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_rank_history'),'-djpeg','-r300');
    
    figure
    plot(diag.t(1:diag.k),diag.mass(1:diag.k)/diag.mass(1)-1,'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Relative deviation of mass','Interpreter','latex','FontSize',20);
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_mass'),'-djpeg','-r300');
    
    figure
    plot(diag.t(1:diag.k),diag.momentum(1:diag.k)-diag.momentum(1),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Deviation of momentum','Interpreter','latex','FontSize',20);
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_momentum'),'-djpeg','-r300');
    
    figure
    plot(diag.t(1:diag.k),diag.energy(1:diag.k)/diag.energy(1)-1,'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Relative deviation of energy','Interpreter','latex','FontSize',20);
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_energy'),'-djpeg','-r300');
    
    figure;
    plot(diag.t(2:diag.k),diag.newton(2:diag.k),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Newton iterations','Interpreter','latex','FontSize',20);
    set(gca,'FontSize',20);
    axis([0 cfg.time.T 0 20])
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_newton_iterations'),'-djpeg','-r300');
    
    figure;
    plot(diag.t(2:diag.k),diag.krylov(2:diag.k),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Krylov iterations','Interpreter','latex','FontSize',20);
    set(gca,'FontSize',20);
    axis([0 cfg.time.T 0 20])
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_krylov_iterations'),'-djpeg','-r300');

elseif test_.type_num == 3

    figure;
    if test_.grid_size_num == 1
        loglog(diag.CFL,diag.L2(:,1),'^-','LineWidth',2);hold on;
    elseif test_.grid_size_num == 2
        loglog(diag.CFL,diag.L2(:,1),'^-','LineWidth',2);hold on;
        loglog(diag.CFL,diag.L2(:,2),'o-','LineWidth',2);hold on;
    end
    loglog(diag.CFL(15:20),5e-8*diag.CFL(15:20).^3,'k','LineWidth',2);
    xlabel('CFL','Interpreter','Latex','FontSize',20);
    ylabel('$L^2$ error','Interpreter','Latex','FontSize',20);
    if test_.grid_size_num == 1
        legend([num2str(test_.grid_size(1,1)) '$\times$' num2str(test_.grid_size(1,2))],'Order = 3','Interpreter','latex','Fontsize',20,'location','northeast');
    elseif test_.grid_size_num == 2
        legend([num2str(test_.grid_size(1,1)) '$\times$' num2str(test_.grid_size(1,2))],[num2str(test_.grid_size(2,1)) '$\times$' num2str(test_.grid_size(2,2))],'Order = 3','Interpreter','latex','Fontsize',20,'location','northwest');
    end
    set(gca,'FontSize',20);
    grid on;
    print(gcf,fullfile(run_dir, cfg.prob_name+'_CFL_vs_L2'),'-djpeg','-r300');
    
    figure;
    if test_.grid_size_num == 1
        semilogx(diag.CFL,diag.rank_SVD_aver(:,1),'^-','LineWidth',2);hold on;
        % semilogx(diag.CFL,diag.rank_ACA_aver(:,1),'^-','LineWidth',2);hold on;
    elseif test_.grid_size_num == 2
        semilogx(diag.CFL,diag.rank_SVD_aver(:,1),'^-','LineWidth',2);hold on;
        % semilogx(diag.CFL,diag.rank_ACA_aver(:,1),'^-','LineWidth',2);hold on;
        semilogx(diag.CFL,diag.rank_SVD_aver(:,2),'o-','LineWidth',2);hold on;
        % semilogx(diag.CFL,diag.rank_ACA_aver(:,2),'o-','LineWidth',2);hold on;
    end
    xlabel('CFL','Interpreter','Latex','FontSize',20);
    ylabel('Average rank','Interpreter','Latex','FontSize',20);
    if test_.grid_size_num == 1
        legend([num2str(test_.grid_size(1,1)) '$\times$' num2str(test_.grid_size(1,2)) ' rank'],'Interpreter','Latex','FontSize',20,'Location','northwest');
    elseif test_.grid_size_num == 2
        legend([num2str(test_.grid_size(1,1)) '$\times$' num2str(test_.grid_size(1,2)) ' rank'],[num2str(test_.grid_size(2,1)) '$\times$' num2str(test_.grid_size(2,2)) ' rank'],'Interpreter','Latex','FontSize',20,'Location','northwest');
    end
    set(gca,'FontSize',20);
    axis([test_.CFL_min test_.CFL_max 0 160])
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_CFL_vs_rank'),'-djpeg','-r300');

    figure;
    if test_.grid_size_num == 1
        semilogx(diag.CFL,diag.newton(:,1),'^-','LineWidth',2);hold on;
        semilogx(diag.CFL,diag.newton(:,1),'^-','LineWidth',2);hold on;
    elseif test_.grid_size_num == 2
        semilogx(diag.CFL,diag.newton(:,1),'^-','LineWidth',2);hold on;
        semilogx(diag.CFL,diag.newton(:,1),'^-','LineWidth',2);hold on;
        semilogx(diag.CFL,diag.newton(:,2),'o-','LineWidth',2);hold on;
        semilogx(diag.CFL,diag.newton(:,2),'o-','LineWidth',2);hold on;
    end
    xlabel('CFL','Interpreter','Latex','FontSize',20);
    ylabel('Newton iterations','Interpreter','Latex','FontSize',20);
    if test_.grid_size_num == 1
        legend([num2str(test_.grid_size(1,1)) '$\times$' num2str(test_.grid_size(1,2))],'Interpreter','Latex','FontSize',20,'Location','southeast');
    elseif test_.grid_size_num == 2
        legend([num2str(test_.grid_size(1,1)) '$\times$' num2str(test_.grid_size(1,2))],[num2str(test_.grid_size(2,1)) '$\times$' num2str(test_.grid_size(2,2))],'Interpreter','Latex','FontSize',20,'Location','southeast');
    end
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_CFL_newton'),'-djpeg','-r300');

    figure;
    if test_.grid_size_num == 1
        semilogx(diag.CFL,diag.krylov(:,1),'^-','LineWidth',2);hold on;
        semilogx(diag.CFL,diag.krylov(:,1),'^-','LineWidth',2);hold on;
    elseif test_.grid_size_num == 2
        semilogx(diag.CFL,diag.krylov(:,1),'^-','LineWidth',2);hold on;
        semilogx(diag.CFL,diag.krylov(:,1),'^-','LineWidth',2);hold on;
        semilogx(diag.CFL,diag.krylov(:,2),'o-','LineWidth',2);hold on;
        semilogx(diag.CFL,diag.krylov(:,2),'o-','LineWidth',2);hold on;
    end
    xlabel('CFL','Interpreter','Latex','FontSize',20);
    ylabel('Krylov iterations','Interpreter','Latex','FontSize',20);
    if test_.grid_size_num == 1
        legend([num2str(test_.grid_size(1,1)) '$\times$' num2str(test_.grid_size(1,2))],'Interpreter','Latex','FontSize',20,'Location','southeast');
    elseif test_.grid_size_num == 2
        legend([num2str(test_.grid_size(1,1)) '$\times$' num2str(test_.grid_size(1,2))],[num2str(test_.grid_size(2,1)) '$\times$' num2str(test_.grid_size(2,2))],'Interpreter','Latex','FontSize',20,'Location','southeast');
    end
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_CFL_krylov'),'-djpeg','-r300');
end


end