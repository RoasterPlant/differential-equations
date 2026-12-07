ax = 0;
bx = 1;
% Set spatial domain and simulation parameters
kappa = .02;               % heat conduction coefficient:
tfinal = 5.5;                % final time
ratio = 26;
m = 6;
% Build grid sizes for a convergence study
nvals = [39];
nplot = 1; % Number of plots per solution
% true solution for comparison:
% For Gaussian initial conditions u(x,0) = exp(-beta * (x-0.4)^2)
beta = 150;
utrue = @(x,t) exp(-(x-0.4).^2 / (4*kappa*t + 1/beta)) / sqrt(4*beta*kappa*t+1);

errors = zeros(size(nvals));
hvals = zeros(size(nvals));
kvals = zeros(size(nvals));

% Select the time-stepping method by name in order to define specific
% parameters
method_name = "FE"; % Must be one of the following options
switch method_name
    case "CN"
        method = @heat_CN;
    case "trbdf2"
        method = @heat_trbdf2;
    case "FE"
        method = @heat_FE;
    otherwise
        error('Unknown method: %s', method_name);
end

% Run the chosen solver for each grid resolution
for i=1:length(nvals)
    m = nvals(i);
    [u, hvals(i), kvals(i), errors(i)] = method(m, utrue, ax, bx, kappa, tfinal, ratio);
    x = linspace(ax,bx,m+2)';
    k = kvals(i);
    tnp = 0;
    nsteps = round(tfinal / k);
    plot_control = max([ceil(nsteps / nplot) 1]);

    clf
    hold on

    xfine = linspace(ax,bx,1001);
    ufine = utrue(xfine, tnp);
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
            axis([0 1 0 1])
            grid on
            title(sprintf('t = %9.5e  após %4i passos temporais com %5i pontos de malha',...
                tnp,n,m+2))
            input('Hit <return> to continue  ');
        end
    end
end

error_table(hvals, errors)
error_loglog(hvals, errors)