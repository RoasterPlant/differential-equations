function utrue = aux(x, t, ax, bx, a)
    arguments
        x 
        t 
        ax = 0
        bx = 1;
        a = 2;
    end
    utrue = eta(x - a*t);
end

function eta = eta(x)
    eta = 0.5 * sign(- x) + 1.5;
end


ax = 0;
bx = 2;
% Set spatial domain and simulation parameters
a = 2;               % advection velocity
tfinal = 0.5;                % final time
ratio = 0.4;
% Build grid sizes for a convergence study
nvals = [49, 99, 199, 399];
periodic = 0;

utrue = @(x, t)  aux(x, t, ax, bx, a);

errors = zeros(size(nvals));
hvals = zeros(size(nvals));
kvals = zeros(size(nvals));
legends = strings(length(nvals) + 1, 1);

% Select the time-stepping method by name in order to define specific
% parameters
method_name = "W"; % Must be one of the following options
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

clf
hold on

xfine = linspace(ax,bx,1001);
ufine = utrue(xfine, tfinal);
plot(xfine,ufine,'r-', 'LineWidth', 1.5)
legends(1) = 'Analítica';
xlabel('x')
ylabel('u')
title(sprintf('Solução em t = %9.5e', tfinal))
axis([ax bx 0.8 2.4])
grid on


% Run the chosen solver for each grid resolution
for i=1:length(nvals)
    m = nvals(i);
    [u, hvals(i), kvals(i), errors(i)] = method(utrue, m, ax, bx, a, tfinal, ratio, periodic);
    x = linspace(ax,bx,m+2)';
    u = u(1:m+2, :);
    k = kvals(i);

    plot(x,u(:, end),'o')
    legends(i + 1) = sprintf('h = %9.2e', hvals(i));
end

legend(legends, 'Location', 'best');

input('Hit <return> to continue  ');

ratios = [0.025 0.1 0.4];
m = 99;
clf
hold on

xfine = linspace(ax,bx,1001);
ufine = utrue(xfine, tfinal);
plot(xfine,ufine,'r-', 'LineWidth', 1.5)
legends(1) = 'Analítica';
xlabel('x')
ylabel('u')
title(sprintf('Solução em t = %9.5e', tfinal))
axis([ax bx 0.8 2.4])
grid on


% Run the chosen solver for each grid resolution
for i=1:length(ratios)
    ratio = ratios(i);
    [u, hvals(i), kvals(i), errors(i)] = method(utrue, m, ax, bx, a, tfinal, ratio, periodic);
    x = linspace(ax,bx,m+2)';
    u = u(1:m+2, :);
    k = kvals(i);

    plot(x,u(:, end),'o')
    legends(i + 1) = sprintf('$\\nu$ = %9.2e', ratio * a);
end

legend(legends, 'Location', 'best', 'Interpreter','latex');