
% decaytest
% test decay1 for various tolerances
%
% From  http://www.amath.washington.edu/~rjl/fdmbook/chapter8  (2007)

t0 = 0;                      % initial time
tf = 4;                  % final time
u0 = [1 0 0 0];                % initial data for u(t) as a vector
K = [1 1000 2];

disp(' ')
disp('       tol         f evaluations')
disp(' ')
for tol = [1e-2]
   fcneval = decay1(t0, tf, u0, K, tol);
   fprintf('  %12.3e   %7i\n',tol,fcneval)
end
   
