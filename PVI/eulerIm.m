function [t, u] = eulerIm(f, tspan, u0, steps)

    % If tspan = [tb, t0, tf], split into backward and forward time steps.
    if numel(tspan) == 3
        tb = tspan(1);
        t0 = tspan(2);
        tf  = tspan(3);
    
        stepsNeg = round(steps * abs(t0 - tb) / (tf - tb));
        stepsPos = steps - stepsNeg;
    
        [tNeg, uNeg] = eulerIm(f, [t0 tb], u0, stepsNeg);
        [tPos, uPos] = eulerIm(f, [t0 tf], u0, stepsPos);
    
        t = [fliplr(tNeg(2:end)), tPos];
        u = [fliplr(uNeg(:, 2:end)), uPos];
        return;
    end

    t = linspace(tspan(1), tspan(2), steps + 1);
    u = zeros(numel(u0), steps + 1);
    u(:, 1) = u0;
    stepSize = (tspan(2) - tspan(1)) / steps;
    aux = @(u_next, u_prev, t) (u_next - u_prev) - stepSize * f(t, u_next); 
    for i = 1:steps
        F = @(u_next) aux(u_next, u(:, i), t(i));
        u(:, i + 1) = fsolve(F, u(:, i), optimoptions("fsolve", Display="none"));
    end
end