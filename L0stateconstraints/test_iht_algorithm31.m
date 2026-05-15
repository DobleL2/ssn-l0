% test_iht_algorithm31.m
clear; clc;

n = 200;
rng(1);

K  = randn(n,n) / sqrt(n);
yd = randn(n,1);

f_handle    = @(u) 0.5 * norm(K*u - yd)^2;
grad_handle = @(u) K' * (K*u - yd);

alpha = 1e-3;
beta  = 1e-2;
b     = 2.0;

% A safe choice is L > ||K||^2 for the quadratic example
Lf = norm(K)^2;
L  = 1.1*Lf;

u0 = zeros(n,1);

opts.maxit   = 300;
opts.tol     = 1e-10;
opts.tolJ    = 1e-12;
opts.verbose = 1;

[u, hist] = iht_algorithm31(u0, f_handle, grad_handle, alpha, beta, L, b, opts);

fprintf('\nFinal objective: %.12e\n', hist.J(end));
fprintf('Final nnz:       %d\n', nnz(abs(u)>0));

figure;
semilogy(0:numel(hist.J)-1, hist.J - min(hist.J) + 1e-16, '-o');
xlabel('iteration');
ylabel('shifted objective');
title('Algorithm 3.1 (IHT)');

figure;
stem(u, 'filled');
xlabel('index');
ylabel('u_i');
title('Recovered sparse control');