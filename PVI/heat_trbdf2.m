function [u,h,k,error] = heat_trbdf2(m, utrue, ax, bx, kappa, tfinal, ratio)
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
    % using the TR-BDF2 method with m interior points.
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
    
    % set up matrices for the TR-BDF2 method:
    r = kappa*k/(h^2);
    e = ones(m,1);
    A = r * spdiags([e -2*e e], [-1 0 1], m, m);
    I = speye(m);

    A1 = I - A/4;
    A2 = I - A/3;

    tn = 0;
    % main time-stepping loop:
    
    for n = 1:nsteps
         % TR (first substep)

         tnp = tn + k/2;
    
         % boundary values u(0,t) and u(1,t) at times tn and tnp:
    
         g0n = u(1, n);
         g1n = u(m+2, n);
         g0np = utrue(ax,tnp);
         g1np = utrue(bx,tnp);
    
         % compute right hand side for linear system:
         uint = u(2:(m+1), n);   % interior points (unknowns)
         rhs = (I + A/4)*uint;
         % fix-up right hand side using BC's (i.e. add boundaries)
         rhs(1) = rhs(1) + (r/4)*(g0n + g0np);
         rhs(m) = rhs(m) + (r/4)*(g1n + g1np);

         umid = A1\rhs;

         % BDF2 (second substep)

         tnp = tnp + k/2;

         g0np = utrue(ax,tnp);
         g1np = utrue(bx,tnp);

         rhs = (4*umid - uint)/3;
         % fix-up right hand side using BC's (i.e. add boundaries)
         rhs(1) = rhs(1) + (r/3)*g0np;
         rhs(m) = rhs(m) + (r/3)*g1np;

         uint = A2\rhs;
    
         % augment with boundary values:
         u(:, n + 1) = [g0np; uint; g1np];
    
         error = max(abs(u(:, n + 1) - utrue(x,tnp)));
         fprintf('at time t = %9.5e  max error =  %9.5e\n',tnp,error)
         tn = tnp;   % for next time step
    end
end
