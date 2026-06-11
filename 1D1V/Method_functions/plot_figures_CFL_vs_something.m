function plot_figures_CFL_vs_something(CFL_,error_table,rank_SVD_aver,rank_ACA_aver,t)

    figure;
    loglog(CFL_,error_table(:,1),'^-','LineWidth',1);hold on
    xlabel('CFL','Interpreter','Latex','FontSize',12)
    ylabel('$L^1$ error','Interpreter','Latex','FontSize',12)
    loglog(CFL_(15:20),1e-8*CFL_(15:20).^3)
    grid on
    
    
    figure;
    loglog(CFL_,error_table(:,5),'^-','LineWidth',1);hold on
    xlabel('CFL','Interpreter','Latex','FontSize',12)
    ylabel('Newton Iterations','Interpreter','Latex','FontSize',12)
    grid on
    
    figure;
    semilogx(CFL_,rank_SVD_aver,'^-','LineWidth',1);hold on
    semilogx(CFL_,rank_ACA_aver,'^-','LineWidth',1);hold on
    xlabel('CFL','Interpreter','Latex','FontSize',12)
    ylabel('Average ank','Interpreter','Latex','FontSize',12)
    legend('SVD rank','ACA rank','Interpreter','Latex','FontSize',16,'Location','northeast');
    grid on

end