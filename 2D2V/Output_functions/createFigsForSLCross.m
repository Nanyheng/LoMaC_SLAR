function createFigsForSLCross(test_,cfg,grid_,run_dir,state,state_noLoMaC,diag,diag_noLoMaC,fig_count)

    [X, V] = meshgrid(grid_.x,grid_.v);

    h = figure; set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
    contourf(X,V,full_svd(state.f)',100,'Linewidth',2,'LineColor','none');
    colorbar
    colormap(jet);
    xlabel('$x$','Interpreter','latex','Fontsize',16);
    ylabel('$v$','Interpreter','latex','Fontsize',16);
    % title(['$t$ = ' num2str(state.t)],'Interpreter','latex','Fontsize',16)
    set(gca,'Fontsize',16,'Linewidth',2,'looseInset',[0 0 0 0]);
    set(gca, 'Position', [0.06 0.58 0.22 0.38]);

    subplot(2,3,2);
    CUR_row_column = zeros(grid_.N_mesh(2), grid_.N_mesh(1));
    CUR_row_column(:,state.f.I) = 1;
    CUR_row_column(state.f.J,:) = 1;
    CUR_row_column = flip(CUR_row_column,1);
    spy(CUR_row_column);
    xticks([]); yticks([]);
    xlabel('$x$','Interpreter','latex','Fontsize',16);
    ylabel('$v$','Interpreter','latex','Fontsize',16);
    title(['t = ' num2str(state.t)],'Interpreter','latex','Fontsize',16)
    set(gca,'Fontsize',16,'Linewidth',2,'looseInset',[0 0 0 0]);
    set(gca, 'Position', [0.37 0.58 0.22 0.38]);

    subplot(2,3,3);
    plot(diag.t(1:diag.k),diag.rank_SVD(1:diag.k),diag.t(1:diag.k),diag.rank_ACA(1:diag.k),'Linewidth',2);
    xlabel('$t$','Interpreter','latex','Fontsize',16);
    ylabel('Rank','Interpreter','latex','Fontsize',16);
    axis([diag.t(1) cfg.time.T 0 min(grid_.N_mesh)]);
    legend('rank of SVD','rank of ACA','Interpreter','latex','Fontsize',16,'location','northeast')
    set(gca,'Fontsize',16,'Linewidth',1,'looseInset',[0 0 0 0]);
    % title('Rank history','Interpreter','latex')
    set(gca, 'Position', [0.7 0.58 0.22 0.38]);
    grid on

    subplot(2,3,4);
    plot(diag.t(1:diag.k),diag.mass(1:diag.k)/diag.mass(1) - 1,'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag_noLoMaC.mass(1:diag.k)/diag_noLoMaC.mass(1)-1,'Linewidth',2); hold on
    xlabel('$t$','Interpreter','latex','Fontsize',16);
    ylabel('Relative deviation of mass','Interpreter','latex','Fontsize',16);
    legend('With LoMaC','Without','Interpreter','latex','Fontsize',16,'Location','northeast');
    set(gca,'Fontsize',16,'Linewidth',2,'looseInset',[0 0 0 0]);
    axis([0 cfg.time.T -5e-4 5e-4])
    grid on
    set(gca, 'Position', [0.06 0.08 0.22 0.38]);

    subplot(2,3,5);
    plot(diag.t(1:diag.k),diag.momentum(1:diag.k)-diag.momentum(1),'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag_noLoMaC.momentum(1:diag.k)-diag_noLoMaC.momentum(1),'Linewidth',2); hold on
    xlabel('$t$','Interpreter','latex','Fontsize',16);
    ylabel('Deviation of momentum','Interpreter','latex','Fontsize',16);
    legend('With LoMaC','Without','Interpreter','latex','Fontsize',16,'Location','northeast');
    set(gca,'Fontsize',16,'Linewidth',2,'looseInset',[0 0 0 0]);
    axis([0 cfg.time.T -5e-4 5e-4])
    grid on
    set(gca, 'Position', [0.37 0.08 0.22 0.38]);

    subplot(2,3,6); 
    plot(diag.t(1:diag.k),diag.energy(1:diag.k)/diag.energy(1)-1,'Linewidth',2); hold on
    plot(diag.t(1:diag.k),diag_noLoMaC.energy(1:diag.k)/diag_noLoMaC.energy(1)-1,'Linewidth',2); hold on
    xlabel('$t$','Interpreter','latex','Fontsize',16);
    ylabel('Relative deviation of energy','Interpreter','latex','Fontsize',16);
    legend('With LoMaC','Without','Interpreter','latex','Fontsize',16,'Location','northeast');
    set(gca,'Fontsize',16,'Linewidth',2,'looseInset',[0 0 0 0]);
    axis([0 cfg.time.T -5e-4 5e-4])
    grid on
    set(gca, 'Position', [0.7 0.08 0.22 0.38]);

    print(gcf,fullfile(run_dir, cfg.prob_name+'_'+num2str(fig_count)),'-dpng','-r300');
    close(h)

end