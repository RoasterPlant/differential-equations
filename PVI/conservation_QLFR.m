function [u,h,k,error] = conservation_QLFR(utrue, F, m, ax, bx, tfinal, ratio, periodic)
    arguments
        utrue
        F
        m
        ax = 0;
        bx = 1;          
        tfinal = 1;                % final time
        ratio = 0.4;
        periodic = 1;
    end
    
    h = (bx-ax)/(m+1);         % h = delta x
    k = ratio*h;                  % time step
    x = linspace(ax,bx,m+2)';  % note x(1)=0 and x(m+2)=1
                               % With periodic BC's there are m+1 unknowns u(2:m+2)
    DF = diff(F);
    f = @(x) double(F(x));
    Df = @(x) double(DF(x));
 
    nsteps = round(tfinal / k);    % number of time steps
    u = zeros(m + 3, nsteps);
    
    if abs(k*nsteps - tfinal) > 1e-5
        % The last step won't go exactly to tfinal.
        disp(' ')
        fprintf('WARNING *** k does not divide tfinal, k = %9.5e\n',k)
        disp(' ')
    end
    
    % initial conditions:
    tn = 0;
    u(1:m+2, 1) = utrue(x, 0);

    I = 2:(m+2); % indices of unknowns
    if periodic
        % periodic boundary conditions:
        u(1, 1) = u(m+2, 1);   % copy value from rightmost unknown to ghost cell on left
        u(m+3, 1) = u(2, 1);   % copy value from leftmost unknown to ghost cell on right
    else
        u(m+3, 1) = utrue(bx + h, 0); 
    end

    % main time-stepping loop:
    
    for n = 1:nsteps
         tnp = tn + k;   % = t_{n+1}
         un = u(:, n);
    
         % Lax-Friedrichs:
         fu = f(un);
         Dfu = Df(un);
         a = abs(R_speed(un, fu, Dfu));
         un(I) = un(I) + 0.5 * k/h * (- fu(I + 1) + fu(I - 1) + a(I).*(un(I + 1) - un(I)) - a(I - 1).*(un(I) - un(I - 1)));
    
         if periodic
             % periodic boundary conditions:
             un(1) = un(m+2);   % copy value from rightmost unknown to ghost cell on left
             un(m+3) = un(2);   % copy value from leftmost unknown to ghost cell on right
         else
             un(1) = utrue(x(1), tnp);
             un(m + 3) = utrue(bx + h, tnp);
         end

         u(:, n + 1) = un;

         error = max(abs(u(1:m+2, n + 1) - utrue(x,tnp)));
         tn = tnp;   % for next time step
    end
end

function R_speed = R_speed(u, fu, Dfu)
    I = (u(2:end) - u(1:(end - 1))) == 0;
    J = ~I;
    K = [false; J];
    R_speed(I) = Dfu(I);
    R_speed(J) = (fu(K) - fu(J))./(u(K) - u(J));
    R_speed = R_speed.';
end
