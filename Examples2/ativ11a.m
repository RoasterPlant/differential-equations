% function utrue = aux(x, t)
%     arguments
%         x 
%         t
%     end
%     if t == 0
%         utrue = eta(x);
%     else
%         I = x < -t;
%         J = x > t;
%         K = ~(I | J);
%         utrue = zeros(size(x));
%         utrue(I) = -1;
%         utrue(J) = 1;
%         utrue(K) = x(K) / t;
%     end
% end
% 
% function eta = eta(x)
%     eta = sign(x);
% end
% 
% function utrue = aux(x, t)
%     arguments
%         x 
%         t
%     end
%     if t == 0
%         utrue = eta(x);
%     else
%         I = x < t/2;
%         J = x >= t/2;
%         utrue = zeros(size(x));
%         utrue(I) = 1.5;
%         utrue(J) = -0.5;
%     end
% end
% 
% function eta = eta(x)
%     eta = sign(-x) + 0.5;
% end

% function utrue = aux(x, t)
%     arguments
%         x 
%         t
%     end
%     if t == 0
%         utrue = eta(x);
%     else
%         I = x < -t;
%         J = x > .5*t;
%         K = ~(I | J);
%         utrue = zeros(size(x));
%         utrue(I) = -1;
%         utrue(J) = .5;
%         utrue(K) = x(K) / t;
%     end
% end
% 
% function eta = eta(x)
%     eta = 0.75 * sign(x) - 0.25;
% end


function utrue = aux(x, t)
    arguments
        x 
        t
    end
    if t == 0
        utrue = eta(x);
    else
        u0 = zeros(size(x)) + 0.2;
        opts = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', 1e-10);
        f = @(u) u - eta(x - u * t);
        utrue = fsolve(f, u0, opts);
    end
end

function eta = eta(x)
    eta = sin(x);
end

% function eta = eta(x)
%     eta = exp(-10*(x - pi).^2);
% end

ax = 2;
bx = 4.5;
% Set spatial domain and simulation parameters
syms F(x);
F(x) = 0.5 * x^2;
tfinal = 0.5;                % final time
ratio = 0.4;
% Build grid sizes for a convergence study
nvals = [99, 199, 399, 799, 999];
legends = strings(length(nvals) + 1, 1);
periodic = 0;

utrue = @(x, t)  aux(x, t);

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
axis([ax bx -1.2 1.2])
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

    plot(x,u(:, end),'.')
    legends(i + 1) = sprintf('h = %9.2e', hvals(i));
end

legend(legends, 'Location', 'best');