function [t, u] = rk4(f, tspan, u0, steps)

    % If tspan = [tb, t0, tf], split into backward and forward time steps.
    if numel(tspan) == 3
        tb = tspan(1);
        t0 = tspan(2);
        tf  = tspan(3);
    
        stepsNeg = round(steps * abs(t0 - tb) / (tf - tb));
        stepsPos = steps - stepsNeg;
    
        [tNeg, uNeg] = rk4(f, [t0 tb], u0, stepsNeg);
        [tPos, uPos] = rk4(f, [t0 tf], u0, stepsPos);
    
        t = [fliplr(tNeg(2:end)), tPos];
        u = [fliplr(uNeg(:, 2:end)), uPos];
        return;
    end

    t = linspace(tspan(1), tspan(2), steps + 1);
    u = zeros(numel(u0), steps + 1);
    u(:, 1) = u0;
    stepSize = (tspan(2) - tspan(1)) / steps;
    for i = 1:steps
        k1 = f(t(i), u(:, i));
        k2 = f(t(i) + stepSize / 2, u(:, i) + stepSize * k1 / 2);
        k3 = f(t(i) + stepSize / 2, u(:, i) + stepSize * k2 / 2);
        k4 = f(t(i) + stepSize, u(:, i) + stepSize * k3);
        u(:, i + 1) = u(:, i) + stepSize * (k1 + 2 * k2 + 2 * k3 + k4)/6;
    end
end