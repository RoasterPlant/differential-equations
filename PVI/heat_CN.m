function [u,h,k,error] = heat_CN(m, utrue, ax, bx, kappa, tfinal, ratio)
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
    % using the Crank-Nicolson method with m interior points.
    %
    % Returns k, h, and the max-norm of the error.
    % This routine can be embedded in a loop on m to test the accuracy,
    % perhaps with calls to error_table and/or error_loglog.
    %
    % From  http://www.amath.washington.edu/~rjl/fdmbook/  (2007)
    
    h = (bx-ax)/(m+1);         % h = delta x
    x = linspace(ax,bx,m+2)';  % note x(1)=0 and x(m+2)=1
                               % u(1)=g0 and u(m+2)=g1 are known from BC's
    k = ratio*h;                  % time step
    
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
    r = (1/2) * kappa* k/(h^2);
    e = ones(m,1);
    A = spdiags([e -2*e e], [-1 0 1], m, m);
    A1 = eye(m) - r * A;
    A2 = eye(m) + r * A;
    
    
    % initialize u and plot:
    tn = 0;
    
    % main time-stepping loop:
    
    for n = 1:nsteps
         tnp = tn + k;   % = t_{n+1}
    
         % boundary values u(0,t) and u(1,t) at times tn and tnp:
    
         g0n = u(1, n);
         g1n = u(m+2, n);
         g0np = utrue(ax,tnp);
         g1np = utrue(bx,tnp);
    
         % compute right hand side for linear system:
         uint = u(2:(m+1), n);   % interior points (unknowns)
         rhs = A2*uint;
         % fix-up right hand side using BC's (i.e. add vector g to A2*uint)
         rhs(1) = rhs(1) + r*(g0n + g0np);
         rhs(m) = rhs(m) + r*(g1n + g1np);
    
         % solve linear system:
         uint = A1\rhs;
    
         % augment with boundary values:
         u(:, n + 1) = [g0np; uint; g1np];
    
         tn = tnp;   % for next time step
         error = max(abs(u(:, n + 1) - utrue(x,tnp)));
         fprintf('at time t = %9.5e  max error =  %9.5e\n',tnp,error)
    end
end
