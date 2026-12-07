function [u,h,k,error] = advection_lf_pbc(utrue, m, ax, bx, a, tfinal, ratio, periodic)
    arguments
        utrue
        m
        ax = 0;
        bx = 1;
        a = 2;               % advection velocity
        tfinal = 1;                % final time
        ratio = 0.4;
        periodic = 1;
    end
    %
    % Solve u_t + au_x = 0  on [ax,bx] with periodic boundary conditions,
    % using the Lax-Wendroff method with m interior points.
    %
    % Returns k, h, and the max-norm of the error.
    % This routine can be embedded in a loop on m to test the accuracy,
    % perhaps with calls to error_table and/or error_loglog.
    %
    % From  http://www.amath.washington.edu/~rjl/fdmbook/  (2007)
    
    h = (bx-ax)/(m+1);         % h = delta x
    k = ratio*h;                  % time step
    nu = a*k/h;                % Courant number
    x = linspace(ax,bx,m+2)';  % note x(1)=0 and x(m+2)=1
    % With periodic BC's there are m+1 unknowns u(2:m+2)
    
    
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
    u(1:m+2, 2) = utrue(x, k);
    
    I = 2:(m+2); % indices of unknowns
    if periodic
        % periodic boundary conditions:
        u(1, 1) = u(m+2, 1);   % copy value from rightmost unknown to ghost cell on left
        u(m+3, 1) = u(2, 1);   % copy value from leftmost unknown to ghost cell on right
        u(1, 2) = u(m+2, 2);   % copy value from rightmost unknown to ghost cell on left
        u(m+3, 2) = u(2, 2);   % copy value from leftmost unknown to ghost cell on right
    else
        u(m+3, 1) = utrue(bx + h, 0); 
        u(m+3, 2) = utrue(bx + h, k); 
    end
    
    % main time-stepping loop:
    
    for n = 1:nsteps
        tnp = tn + k;   % = t_{n+1}
        bound = u(m + 2, n);
    
        % Leapfrog:
        u(I, n + 2) = u(I, n) - nu*(u(I + 1, n + 1) - u(I - 1, n + 1));
    
        if periodic
            % periodic boundary conditions:
            u(1, n + 2) = u(m+2, n + 2);   % copy value from rightmost unknown to ghost cell on left
            u(m+3, n + 2) = u(2, n + 2);   % copy value from leftmost unknown to ghost cell on right
        else
            u(1, n + 2) = utrue(x(1), tnp);
            u(m + 3, n + 2) = bound;
        end
    
        error = max(abs(u(1:m+2, n + 1) - utrue(x,tnp)));
        fprintf('at time t = %9.5e  max error =  %9.5e\n',tnp,error)
        tn = tnp;   % for next time step
    end
end


