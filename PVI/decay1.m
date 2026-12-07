function fcneval = decay1(t0, tf, u0, K, tol)

    aux = @(t, u) f(t, u, K);
    options = odeset('AbsTol',tol,'RelTol',tol);
    odesolution = ode113(aux,[t0 tf],u0,options);
    stats = odesolution.stats;
    fcneval = stats.nfevals;
    
    clf
    hold on
    t = linspace(0, tf, 500);
    u = deval(odesolution, t);
    plot(t, u, 'LineWidth', 1.5);
    n = length(u0);
    labels = strings(n, 1);
    xlabel("t")
    ylabel("Concentração (u)")
    for i = 1:n
        labels(i) = "u" + i;
    end
    legend(labels, "Location", "best");
    axis([t0 tf -.1 1.1]);
    grid on;
    box on;
end

function f = f(t, u, K)
    n = length(u);
    mdiag = [-K 0];
    A = spdiags([-mdiag; mdiag].', [-1 0], n, n);
    f = A * u;
end