% Parameters for the linear advection equation
a = 1;        % Advection speed (must be > 0)
L = 1;        % Length of the spatial domain
N = 49;       % Number of interior grid points
h = L / (N+1); % Spatial step size
k = 0.8*h;
epsilon = a/h;

% Constructing the matrix A using the Toeplitz method
% For U' = AU, the coefficients are -epsilon for U_j and epsilon for U_{j-1}

% Define the first column of the Toeplitz matrix
c = zeros(N + 1, 1);
c(1) = epsilon;   % Main diagonal

% Define the first row of the Toeplitz matrix
r = zeros(1, N + 1);
r(1) = epsilon;   % Main diagonal
r(2) = -epsilon;

% Generate the Toeplitz matrix A
A = toeplitz(c, r);
A(end, 1) = -epsilon;

% Compute the eigenvalues of A
eigenvalues_A = eig(A);
z = k * eigenvalues_A;

[X, Y] = meshgrid(linspace(-2.5, 0, 150), linspace(-1.5, 1.5, 300));
f = @(x, y) (x + 1).^2 + y.^2 - 1;
mask = (f(X, Y) <= 0);

% Plot the eigenvalues
figure;
hold on
scatter(X(mask), Y(mask), 6, [0.8 0.8 0.8], 'filled');
fimplicit(f, [-2.5 0 -2.5 2.5], 'k', 'LineWidth', 1.5);
% plot(real(eigenvalues_A), imag(eigenvalues_A), 'o');
plot(real(z), imag(z), 'bo');
% legend("Autovalores", 'Location', 'best')
grid on;
axis equal;
xlabel('Parte Real');
ylabel('Parte Imaginária');
xline(0); % Linha vertical no X = 0
yline(0); % Linha horizontal no Y = 0
axis([-2.5 2.5 -1.5 1.5]); 

hold off
% Note: Because standard non-periodic boundary conditions result in a 
% strictly lower triangular matrix, all eigenvalues will algebraically 
% evaluate to -epsilon and appear as a single point on the real axis.