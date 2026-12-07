function s = eval_buckley_leverett(x, t, x0, sL, sR, s_star, xi_L, sigma, fp)
    % Supports vector x (with scalar t) or matching-size vectors (x, t)
    if isscalar(t)
        t = repmat(t, size(x));
    end
    s = zeros(size(x));
    
    for i = 1:numel(x)
        if t(i) == 0
            % Initial condition at t = 0
            if x(i) < x0
                s(i) = sL;
            else
                s(i) = sR;
            end
        elseif t(i) > 0
            xi = (x(i) - x0) / t(i);
            if xi < xi_L
                % Left constant state
                s(i) = sL;
            elseif xi <= sigma
                % Rarefaction fan: solve f'(s) = xi on [s_star, sL]
                s(i) = fzero(@(val) fp(val) - xi, [s_star, sL]);
            else
                % Ahead of shock (right constant state)
                s(i) = sR;
            end
        else
            error('Time t must be non-negative.');
        end
    end
end

ax = 0;
bx = 1;
M = 2;
sL = 1.0;
sR = 0.2;
x0 = 0.05;

% Fractional flow f(s) and its derivative f'(s)
f  = @(s) M*(s.^2) ./ (M * s.^2 + (1 - s).^2);
fp = @(s) (2 * M * s .* (1 - s)) ./ ((M * s.^2 + (1 - s).^2).^2);

% 1. Solve Oleinik tangency condition: f'(s_star) = (f(s_star) - f(sR)) / (s_star - sR)
% Note: Exact algebraic value for a=0.5, sR=0.2 is (sqrt(6) - 1) / 3
tangent_eq = @(s) fp(s) - (f(s) - f(sR)) ./ (s - sR);
s_star = fzero(tangent_eq, [0.3, 0.9]);
sigma  = fp(s_star);     % Shock speed
xi_L   = fp(sL);         % Trailing edge speed (= 0 for sL = 1)
% Set spatial domain and simulation parameters
syms F(x);
F(x) = (M * x^2)/(M * x^2 + (1 - x)^2);
tfinal = 0.25;                % final time
ratio = 0.4;
% Build grid sizes for a convergence study
nvals = [999, 799, 399, 199, 99];
legends = strings(length(nvals) + 1, 1);
periodic = 0;

utrue = @(x, t)  eval_buckley_leverett(x, t, x0, sL, sR, s_star, xi_L, sigma, fp);

errors = zeros(size(nvals));
hvals = zeros(size(nvals));
kvals = zeros(size(nvals));

clf
hold on

xfine = linspace(ax,bx,1001);
ufine = utrue(xfine, tfinal);
plot(xfine,ufine,'r-', 'LineWidth', 1.5)
legends(1) = 'Analítica';
xlabel('x')
ylabel('u')
title(sprintf('Solução em t = %9.5e', tfinal))
% axis([ax bx 0.8 2.4])
grid on

% Run the chosen solver for each grid resolution
for i=1:length(nvals)
    m = nvals(i);
    tic
    [u, hvals(i), kvals(i), errors(i)] = conservation_QLFR(utrue, F, nvals(i), ax, bx, tfinal, ratio, periodic);
    time = toc;
    fprintf('%.5f\n', time);
    x = linspace(ax,bx,m+2)';
    u = u(1:m+2, :);
    k = kvals(i);

    plot(x,u(:, end),'o')
    legends(i + 1) = sprintf('h = %9.2e', hvals(i));
end

legend(legends, 'Location', 'best');