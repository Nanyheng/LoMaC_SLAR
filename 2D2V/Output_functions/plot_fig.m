function [] = plot_fig(run_dir, test_, cfg, grid_, diag, hist)

if test_.type_num == 1

    Nx = grid_.N_mesh(grid_.x_modes(1));
    Nv = grid_.N_mesh(grid_.v_modes(1));
    x  = grid_.x{1};
    v  = grid_.v{1};

    figure;
    if cfg.prob_num == 1 || cfg.prob_num == 2 || cfg.prob_num == 4
        slice_index = {1, Nv/2};
    else
        slice_index = {1, floor(Nv*11/20)};
    end
    [X, V] = meshgrid(x,v);
    contourf(X,V,ht.evaluate_slice(hist.buf(hist.head).f_ht,1:Nx,1:Nv,slice_index{:})',100,'LineColor','none','Linewidth',2); colormap(jet); colorbar;
    xlabel('$x^{(1)}$','Interpreter','latex','FontSize',20)
    ylabel('$v^{(1)}$','Interpreter','latex','FontSize',20)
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
    plot(diag.t(1:diag.k),diag.rank_ht(1:diag.k,2),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_ht(1:diag.k,3),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_ht(1:diag.k,4),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_ht(1:diag.k,5),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_ht(1:diag.k,6),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_ht(1:diag.k,7),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Rank','Interpreter','latex','FontSize',20);
    % axis([diag.t(1) diag.t(diag.k) 0 min(size(V))]);
    legend('$r_{12}$','$r_{34}$','$r_{1}$','$r_{2}$','$r_{3}$','$r_{4}$','Interpreter','latex','Fontsize',20,'location','northwest')
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_rank_history'),'-djpeg','-r300');

    figure;
    plot(diag.t(1:diag.k),diag.rank_htaca(1:diag.k,2),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_htaca(1:diag.k,3),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_htaca(1:diag.k,4),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_htaca(1:diag.k,5),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_htaca(1:diag.k,6),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag.rank_htaca(1:diag.k,7),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Actual HTACA Rank','Interpreter','latex','FontSize',20);
    % axis([diag.t(1) diag.t(diag.k) 0 min(size(V))]);
    legend('$r_{12}$','$r_{34}$','$r_{1}$','$r_{2}$','$r_{3}$','$r_{4}$','Interpreter','latex','Fontsize',20,'location','northwest')
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_htaca_rank_history'),'-djpeg','-r300');

    figure
    plot(diag.t(1:diag.k),diag.compress(1:diag.k),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Compression ratio','Interpreter','latex','FontSize',20);
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_compression'),'-djpeg','-r300');
    
    figure
    plot(diag.t(1:diag.k),diag.mass(1:diag.k)/diag.mass(1)-1,'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Relative deviation of mass','Interpreter','latex','FontSize',20);
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_mass'),'-djpeg','-r300');
    
    figure
    if cfg.prob_num == 4
        % plot(diag.t(1:diag.k),diag.momentum(1:diag.k,1)/diag.momentum(1,1)-1,'Linewidth',2);
        plot(diag.t(1:diag.k),diag.momentum(1:diag.k,1)-diag.momentum(1,1),'Linewidth',2);
    else
        plot(diag.t(1:diag.k),diag.momentum(1:diag.k,1)-diag.momentum(1,1),'Linewidth',2);
    end
    xlabel('$t$','Interpreter','latex','FontSize',20);
    if cfg.prob_num == 5
        % ylabel('Relative deviation of $x^{(1)}$ momentum','Interpreter','latex','FontSize',12);
        ylabel('Deviation of momentum in $x^{(1)}$','Interpreter','latex','FontSize',20);
    else
        ylabel('Deviation of momentum in $x^{(1)}$','Interpreter','latex','FontSize',20);
    end
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_momentum1'),'-djpeg','-r300');

    figure
    if cfg.prob_num == 4
        % plot(diag.t(1:diag.k),diag.momentum(1:diag.k,2)/diag.momentum(1,2)-1,'Linewidth',2);
        plot(diag.t(1:diag.k),diag.momentum(1:diag.k,2)-diag.momentum(1,2),'Linewidth',2);
    else
        plot(diag.t(1:diag.k),diag.momentum(1:diag.k,2)-diag.momentum(1,2),'Linewidth',2);
    end    
    xlabel('$t$','Interpreter','latex','FontSize',20);
    if cfg.prob_num == 5
        % ylabel('Relative deviation of $x^{(2)}$ momentum','Interpreter','latex','FontSize',12);
        ylabel('Deviation of momentum in $x^{(2)}$','Interpreter','latex','FontSize',20);
    else
        ylabel('Deviation of momentum in $x^{(2)}$','Interpreter','latex','FontSize',20);
    end
    set(gca,'FontSize',20);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_momentum2'),'-djpeg','-r300');
    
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
    axis([0 cfg.time.T 0 20]);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_newton_iterations'),'-djpeg','-r300');
    
    figure;
    plot(diag.t(2:diag.k),diag.krylov(2:diag.k),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','FontSize',20);
    ylabel('Krylov iterations','Interpreter','latex','FontSize',20);
    set(gca,'FontSize',20);
    axis([0 cfg.time.T 0 20]);
    grid on
    print(gcf,fullfile(run_dir, cfg.prob_name+'_krylov_iterations'),'-djpeg','-r300');


end


end