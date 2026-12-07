function utrue = aux(x, t, ax, bx, a)
    arguments
        x 
        t 
        ax = 0
        bx = 1;
        a = 2;
    end
    % true solution for comparison


    % For periodic BC's, we need the periodic extension of eta(x).
    % Map x-a*t back to unit interval:
    xlen = bx - ax;

    xat = rem(x - a*t - ax, xlen);
    ineg = find(xat<0);
    xat(ineg) = xat(ineg) + xlen;
    xat = xat + ax;
    utrue = etaS(xat);
end

function eta = eta(x, beta)
    arguments
        x 
        beta = 600;
    end
    eta = exp(-beta*(x - 0.5).^2);
end

function etaS = etaS(x, beta, xi)
    arguments
        x 
        beta = 100;
        xi = 80;
    end
    etaS = exp(-beta*(x - 0.5).^2) .* sin(xi * x);
end

ax = 0;
bx = 1;
% Set spatial domain and simulation parameters
a = 2;               % advection velocity
tfinal = 0.1;                % final time
ratio = 0.4;
% Build grid sizes for a convergence study
nvals = [49, 99, 199, 399];
nplot = 1; % Number of plots per solution

utrue = @(x, t)  aux(x, t, ax, bx, a);

errors = zeros(size(nvals));
hvals = zeros(size(nvals));
kvals = zeros(size(nvals));

% Select the time-stepping method by name in order to define specific
% parameters
method_name = "LF"; % Must be one of the following options
switch method_name
    case "LW"
        method = @advection_LW_pbc;
    case "W"
        method = @advection_W_pbc;
    case "LFR"
        method = @advection_LFR_pbc;
    case "UP"
        method = @advection_up_pbc;
    case "LF"
        method = @advection_lf_pbc;
    otherwise
        error('Unknown method: %s', method_name);
end

% Run the chosen solver for each grid resolution
for i=1:length(nvals)
    m = nvals(i);
    [u, hvals(i), kvals(i), errors(i)] = method(utrue, m, ax, bx, a, tfinal, ratio);
    x = linspace(ax,bx,m+2)';
    u = u(1:m+2, :);
    k = kvals(i);
    tnp = 0;
    nsteps = round(tfinal / k);
    plot_control = max([ceil(nsteps / nplot) 1]);

    clf
    hold on

    xfine = linspace(ax,bx,1001);
    ufine = utrue(xfine, tnp);

    % Group velocity estimation:

    % [umax0, imax0] = max(utrue(xfine, 0));
    % [umax1, imax1] = max(u(:, end));
    % v = (x(imax1) - xfine(imax0))/tfinal;
    % fprintf('Velocidade de grupo: v = %0.4f', v);
    
    plot(x,u(:, 1),'b-')
    plot(xfine,ufine,'r--', 'LineWidth', 1.5)
    legend('Numérica', 'Analítica')
    xlabel('x')
    ylabel('u')
    grid on
    title('Dados iniciais em t = 0')

    input('Hit <return> to continue  ');
    for n = 1:nsteps
        clf
        hold on
        tnp = tnp + k;
        if mod(n,plot_control)==0 || n==nsteps
            ufine = utrue(xfine,tnp);
            plot(x,u(:, n),'b-', 'LineWidth', 1.2)
            plot(xfine,ufine,'r--', 'LineWidth', 1.5)
            legend('Numérica', 'Analítica')
            xlabel('x')
            ylabel('u')
            axis([0 1 -1 1])
            grid on
            title(sprintf('t = %9.5e  após %4i passos temporais com %5i pontos de malha',...
                tnp,n,m+2))
            input('Hit <return> to continue  ');
        end
    end
end

error_table(hvals, errors)
error_loglog(hvals, errors)