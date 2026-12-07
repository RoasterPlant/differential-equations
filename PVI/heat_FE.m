function [u,h,k,error] = heat_FE(m, utrue, ax, bx, kappa, tfinal, ratio)
    arguments
        m
        utrue
        ax = 0;
        bx = 1;
        kappa = .02;               % heat conduction coefficient:
        tfinal = 1;                % final time
        ratio = 4;
    end
    %
    % heat_CN.m
    %
    % Solve u_t = kappa * u_{xx} on [ax,bx] with Dirichlet boundary conditions,
    % using the Forward Euler method with m interior points.
    %
    % Returns k, h, and the max-norm of the error.
    % This routine can be embedded in a loop on m to test the accuracy,
    % perhaps with calls to error_table and/or error_loglog.
    %
    % From  http://www.amath.washington.edu/~rjl/fdmbook/  (2007)
    
    h = (bx-ax)/(m+1);         % h = delta x
    x = linspace(ax,bx,m+2)';  % note x(1)=0 and x(m+2)=1
                               % u(1)=g0 and u(m+2)=g1 are known from BC's
    k = ratio*h^2;                  % time step
    
    nsteps = round(tfinal / k);    % number of time steps
    u = zeros(m + 2, nsteps);
    
    if abs(k*nsteps - tfinal) > 1e-5
       % The last step won't go exactly to tfinal.
       disp(' ')
       fprintf('WARNING *** k does not divide tfinal, k = %9.5e\n',k)
       disp(' ')
    end
     
    % initial conditions:
    u(:, 1) = utrue(x,0);
    
    
    % Each time step we solve MOL system U' = AU + g using the Trapezoidal method
    
    % set up matrices:
    r = kappa* k/(h^2);
    e = ones(m,1);
    A = eye(m) + r * spdiags([e -2*e e], [-1 0 1], m, m);
    
    % initialize u and plot:
    tn = 0;    
    
    % main time-stepping loop:
    
    for n = 1:nsteps
         tnp = tn + k;

         uint = u(2:(m+1), n);   % interior points (unknowns)

         % time step:
         uint = A*uint;

         % fix-up right hand side using BC's (i.e. add vector g to A*uint)
         uint(1) = uint(1) + r*u(1, n);
         uint(m) = uint(m) + r*u(m + 2, n);
    
         % augment with boundary values:
         u(:, n + 1) = [utrue(ax,tnp); uint; utrue(bx,tnp)];
    
         % plot results at desired times:
         error = max(abs(u(:, n + 1) - utrue(x,tnp)));
         fprintf('at time t = %9.5e  max error =  %9.5e\n',tnp,error)
         tn = tnp;   % for next time step
    end
end
