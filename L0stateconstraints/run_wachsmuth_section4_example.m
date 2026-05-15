clear; clc; close all;

% ============================================================
% Example from Section 4 of Wachsmuth (2019)
%   f(u) = 1/2 ||y_u - y_d||^2
%   -Delta y = u in Omega=(0,1)^2, y=0 on boundary
%   alpha = 0.01, beta = 0.01, b = 4, u0 = 0
% State: P1 FEM
% Control: P0 (piecewise constant on triangles)
% ============================================================

% ----------------------------
% Parameters from the paper
% ----------------------------
alpha = 0.01;
beta  = 0.01;
b     = 4.0;

% Mesh parameter:
% If you set N = 500, you get about 500,000 triangles, like the paper.
% Start much smaller first.
N = 60;   % try 40, 60, 80 first

% IHT parameters
maxit   = 200;
tol     = 1e-8;
verbose = true;

% Fixed step size. You can increase if needed.
L = 1.0;

% ----------------------------
% Build regular mesh on (0,1)^2
% ----------------------------
model = createpde();
R1 = [3,4,0,1,1,0,0,0,1,1]';
gd = R1;
ns = char('R1');
ns = ns';
sf = 'R1';
dl = decsg(gd,sf,ns);
geometryFromEdges(model,dl);

generateMesh(model, 'Hmax', 1/N, 'GeometricOrder', 'linear');

mesh = model.Mesh;
p = mesh.Nodes;          % 2 x nNodes
t = mesh.Elements;       % 3 x nElem
nNodes = size(p,2);
nElem  = size(t,2);

fprintf('Nodes      : %d\n', nNodes);
fprintf('Triangles  : %d\n', nElem);

% ----------------------------
% FEM matrices for -Delta y = u, y=0
% ----------------------------
[K, M, areas, centroids, B, interior] = assemble_poisson_P1_P0(p, t);

% Desired state evaluated at nodes
x = p(1,:)';
y = p(2,:)';
yd = 10*x .* sin(5*x) .* cos(7*y);

% Restrict to interior nodes
Kii = K(interior, interior);
Mii = M(interior, interior);
ydi = yd(interior);

% Initial control: P0 on triangles
u = zeros(nElem,1);

% History
hist.J   = zeros(maxit+1,1);
hist.f   = zeros(maxit+1,1);
hist.nnz = zeros(maxit+1,1);
hist.du  = zeros(maxit,1);

% Initial cost
[yfull, yi] = solve_state(Kii, B, u, nNodes, interior);
fval = 0.5 * (yi - ydi)' * Mii * (yi - ydi);
Jval = fval + 0.5*alpha*sum(areas .* (u.^2)) + beta*sum(areas .* (abs(u)>0));

hist.f(1)   = fval;
hist.J(1)   = Jval;
hist.nnz(1) = nnz(abs(u)>0);

if verbose
    fprintf('%4s   %14s   %14s   %10s   %12s\n', 'k', 'J', 'f', 'nnz', '||du||');
    fprintf('%4d   %14.6e   %14.6e   %10d   %12s\n', 0, Jval, fval, hist.nnz(1), '-');
end

% ============================================================
% IHT iteration
% ============================================================
for k = 1:maxit

    % State solve
    [yfull, yi] = solve_state(Kii, B, u, nNodes, interior);

    % Adjoint solve:
    % -Delta p = y - yd, p=0 on boundary
    rhs_p = Mii * (yi - ydi);
    pi = Kii \ rhs_p;

    pfull = zeros(nNodes,1);
    pfull(interior) = pi;

    % L2-gradient with P0 controls:
    % grad_f on each triangle = average of adjoint on that triangle
    grad = elementwise_mean(t, pfull);

    % IHT pointwise update with area weights
    u_new = iht_update_weighted(u, grad, areas, alpha, beta, L, b);

    % New cost
    [~, yi_new] = solve_state(Kii, B, u_new, nNodes, interior);
    fval_new = 0.5 * (yi_new - ydi)' * Mii * (yi_new - ydi);
    Jval_new = fval_new + 0.5*alpha*sum(areas .* (u_new.^2)) + beta*sum(areas .* (abs(u_new)>0));

    du = norm(u_new - u);

    hist.f(k+1)   = fval_new;
    hist.J(k+1)   = Jval_new;
    hist.nnz(k+1) = nnz(abs(u_new)>0);
    hist.du(k)    = du;

    if verbose
        fprintf('%4d   %14.6e   %14.6e   %10d   %12.4e\n', ...
            k, Jval_new, fval_new, hist.nnz(k+1), du);
    end

    if du < tol
        u = u_new;
        hist.J   = hist.J(1:k+1);
        hist.f   = hist.f(1:k+1);
        hist.nnz = hist.nnz(1:k+1);
        hist.du  = hist.du(1:k);
        fprintf('\nConverged at iteration %d.\n', k);
        break;
    end

    u = u_new;
end

% Final state
[yfull, yi] = solve_state(Kii, B, u, nNodes, interior);

% ============================================================
% Plots
% ============================================================

figure;
trisurf(t', p(1,:), p(2,:), yfull, 'EdgeColor','none');
view(3); camlight; lighting gouraud;
title('State y_h');
xlabel('x_1'); ylabel('x_2'); zlabel('y_h');

figure;
patch('Faces', t', 'Vertices', p', ...
      'FaceVertexCData', u, ...
      'FaceColor', 'flat', ...
      'EdgeColor', 'none');
view(2);   % usa view(3) si quieres inclinar la figura, pero sigue siendo color por cara
axis equal tight;
colorbar;
title('Control u_h (piecewise constant on triangles)');
xlabel('x_1'); ylabel('x_2');

figure;
plot(0:numel(hist.J)-1, hist.J, '-o', 'LineWidth', 1.2);
grid on;
xlabel('iteration');
ylabel('J(u^k)');
title('Objective history');

figure;
plot(0:numel(hist.nnz)-1, hist.nnz, '-o', 'LineWidth', 1.2);
grid on;
xlabel('iteration');
ylabel('nnz(u^k)');
title('Number of nonzero elements');

fprintf('\nFinal values:\n');
fprintf('J(u)           = %.12e\n', hist.J(end));
fprintf('f(u)           = %.12e\n', hist.f(end));
fprintf('nnz(u)         = %d\n', nnz(abs(u)>0));
fprintf('support measure approx = %.12e\n', sum(areas .* (abs(u)>0)));