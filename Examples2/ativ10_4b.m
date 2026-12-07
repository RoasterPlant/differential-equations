% Parameters for the linear advection equation
a = -1;        % Advection speed (must be > 0)
L = 1;        % Length of the spatial domain
Nvals = [49; 99; 199; 399; 799];       % Number of interior grid points
h = L / (N+1); % Spatial step size
k = 0.8*h;
epsilon = a/h;

density = zeros(length(Nvals), 1);

for i = 1:length(Nvals)
    N = Nvals(i);
    c = zeros(N + 1, 1);
    c(1) = -epsilon;   % Main diagonal
    c(2) = epsilon;    % First subdiagonal
    
    % Define the first row of the Toeplitz matrix
    r = zeros(1, N + 1);
    r(1) = -epsilon;   % Main diagonal
    
    % Generate the Toeplitz matrix A
    A = toeplitz(c, r);
    A(1, end) = epsilon;
    I = eye(N + 1);
    Q = inv(I - epsilon*k/2 * A) * (I + epsilon*k/2 * A);
    density(i) = sum(Q ~= 0, 'all')/(N + 1)^2;
end
table(Nvals + 1, density)