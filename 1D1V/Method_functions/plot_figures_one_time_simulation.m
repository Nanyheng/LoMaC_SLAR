function plot_figures_one_time_simulation(f,E_energy,mass,momentum,energy,rank_SVD,rank_ACA,x,v,t)

    figure; 
    [X,V] = meshgrid(x,v); 
    [C,h] = contourf(X,V,full_svd(f)',100);
    set(h,'LineColor','none');
    colormap(jet);
    colorbar;
    xlabel('$x$','Interpreter','latex','FontSize',12); 
    ylabel('$v$','Interpreter','latex','FontSize',12);

    figure; 
    plot(t,rank_SVD,t,rank_ACA,'LineWidth',1); 
    xlabel('$x$','Interpreter','latex','FontSize',12); 
    ylabel('$v$','Interpreter','latex','FontSize',12); 
    legend('SVD rank','ACA rank','Interpreter','latex','FontSize',12);

    figure; 
    semilogy(t,E_energy,'LineWidth',1); 
    xlabel('$t$','Interpreter','latex','FontSize',12); 
    ylabel('Electric energy','Interpreter','latex','FontSize',12);

    figure; 
    plot(t,mass - mass(1),'LineWidth',1); 
    xlabel('$t$','Interpreter','latex','FontSize',12); 
    ylabel('Deviation of mass','Interpreter','latex','FontSize',12);

    figure; 
    plot(t,momentum - momentum(1),'LineWidth',1); 
    xlabel('$t$','Interpreter','latex','FontSize',12); 
    ylabel('Deviation of momentum','Interpreter','latex','FontSize',12);

    figure; 
    plot(t,energy - energy(1),'LineWidth',1); 
    xlabel('$t$','Interpreter','latex','FontSize',12); 
    ylabel('Deviation of energy','Interpreter','latex','FontSize',12);

end