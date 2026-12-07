g = @(t) (t * (t * (t * (t - 6) + 12) - 14) + 9) / (1 + t)^2;
f = @(t, u) u^2 - g(t);
%tb = -2; % Comment this if Initial data is defined on the left boundary o time interval
t0 = 0; %Initial data
tf = 40;
u0 = 2;
m = 12;
nvals = 2.^(linspace(m - 4, m, 5));
errors = zeros(size(nvals));
hvals = (tf - t0) ./ nvals;

method_name = "eulerIm"; % Must be one of the following options
switch method_name
    case "eulerIm"
        method = @eulerIm;
    case "eulerEx"
        method = @eulerEx;
    case "rk4"
        method = @rk4;
    case "am2"
        method = @am2;
    otherwise
        error('Unknown method: %s', method_name);
end

u_true = @(t) (1 - t) .* (2 - t) ./ (1 + t);
T = linspace(t0, tf, 1000);

plot(T, u_true(T), 'LineWidth', 1.5)
xlabel('x');
ylabel('y');

hold on

labels = strings(length(nvals) + 1, 1);
labels(1) = 'Solução Analítica';

for i=1:length(nvals)
    % method gets [tb t0 tf] if tb is defined; [t0 tf] if else.
    [t, u] = method(f, [t0 tf], u0, nvals(i));
    scatter(t, u, 10, "filled")
    errors(i) = vecnorm(u - u_true(t), inf, 2);
    labels(i + 1) = sprintf('h = %0.3e', hvals(i));
end

legend(labels, 'Location', 'eastoutside');

hold off

error_table(hvals, errors)