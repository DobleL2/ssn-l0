function [u, hist] = iht_algorithm31(u0, f_handle, grad_handle, alpha, beta, L, b, opts)
%IHT_ALGORITHM31  MATLAB implementation of Algorithm 3.1 from
% Wachsmuth (2019): Iterative hard-thresholding (fixed step size).
%
% Solves approximately:
%   min_u f(u) + (alpha/2)*||u||_2^2 + beta*||u||_0
%   s.t. |u_i| <= b
%
% INPUTS
%   u0           initial iterate (column vector or array)
%   f_handle     function handle: f = f_handle(u)
%   grad_handle  function handle: g = grad_handle(u)
%   alpha        >= 0
%   beta         > 0
%   L            > 0   (in theory, choose L > Lipschitz constant of grad f)
%   b            bound for box constraint |u_i| <= b
%                can be finite or Inf
%   opts         optional struct with fields:
%                .maxit      maximum iterations           (default 500)
%                .tol        stopping tolerance on step   (default 1e-8)
%                .tolJ       stopping tolerance on J      (default 1e-12)
%                .verbose    0/1                          (default 1)
%
% OUTPUTS
%   u            final iterate
%   hist         struct with iteration history
%
% NOTE
% The L0 term is interpreted in the discrete sense:
%   ||u||_0 = number of nonzero components of u
% If you are using FEM with lumped masses / element areas, adapt the cost
% accordingly in the function "full_objective" below.

    if nargin < 8
        opts = struct();
    end
    if ~isfield(opts, 'maxit'),   opts.maxit = 500;      end
    if ~isfield(opts, 'tol'),     opts.tol   = 1e-8;     end
    if ~isfield(opts, 'tolJ'),    opts.tolJ  = 1e-12;    end
    if ~isfield(opts, 'verbose'), opts.verbose = 1;      end

    % Basic checks
    if beta <= 0
        error('beta must be > 0.');
    end
    if alpha < 0
        error('alpha must be >= 0.');
    end
    if L <= 0
        error('L must be > 0.');
    end
    if ~(isfinite(b) || isinf(b))
        error('b must be finite or Inf.');
    end

    % Enforce feasibility of initial point
    u = project_box(u0, b);

    % History allocation
    hist.J      = zeros(opts.maxit+1,1);
    hist.f      = zeros(opts.maxit+1,1);
    hist.nnz    = zeros(opts.maxit+1,1);
    hist.step   = zeros(opts.maxit,1);
    hist.relstep= zeros(opts.maxit,1);

    % Initial values
    fval = f_handle(u);
    hist.f(1)   = fval;
    hist.nnz(1) = nnz(abs(u) > 0);
    hist.J(1)   = full_objective(u, fval, alpha, beta);

    if opts.verbose
        fprintf('%4s  %14s  %14s  %10s  %12s\n', ...
                'k', 'J(u^k)', 'f(u^k)', 'nnz', '||du||');
        fprintf('%4d  %14.6e  %14.6e  %10d  %12s\n', ...
                0, hist.J(1), hist.f(1), hist.nnz(1), '-');
    end

    for k = 1:opts.maxit
        g = grad_handle(u);

        % One IHT step = exact solution of the scalar subproblems
        u_new = iht_pointwise_update(u, g, alpha, beta, L, b);

        % Diagnostics
        fval_new = f_handle(u_new);
        J_new    = full_objective(u_new, fval_new, alpha, beta);

        du       = u_new - u;
        nrm_du   = norm(du(:));
        rel_du   = nrm_du / max(1, norm(u(:)));

        hist.f(k+1)    = fval_new;
        hist.nnz(k+1)  = nnz(abs(u_new) > 0);
        hist.J(k+1)    = J_new;
        hist.step(k)   = nrm_du;
        hist.relstep(k)= rel_du;

        if opts.verbose
            fprintf('%4d  %14.6e  %14.6e  %10d  %12.4e\n', ...
                    k, J_new, fval_new, hist.nnz(k+1), nrm_du);
        end

        % Stopping tests
        if nrm_du <= opts.tol || abs(J_new - hist.J(k)) <= opts.tolJ
            u = u_new;
            hist.k_final = k;
            trim = k+1;
            hist.J       = hist.J(1:trim);
            hist.f       = hist.f(1:trim);
            hist.nnz     = hist.nnz(1:trim);
            hist.step    = hist.step(1:k);
            hist.relstep = hist.relstep(1:k);
            return;
        end

        u = u_new;
    end

    hist.k_final = opts.maxit;
end


% ============================================================
% Pointwise update associated with Corollary 3.9 / Lemma 3.10
% ============================================================
function u_new = iht_pointwise_update(uk, gk, alpha, beta, L, b)
% Solves, componentwise:
%   min_u gk*u + (L/2)(u-uk)^2 + (alpha/2)u^2 + beta*|u|_0
%   s.t. |u| <= b
%
% Tie-breaking rule: choose 0 when both 0 and the nonzero candidate
% give the same value. This matches the measurable selection idea used
% in the paper.

    denom = L + alpha;

    % Minimizer of the convex part on the box, ignoring the L0-penalty
    q = (L .* uk - gk) ./ denom;
    u_cand = project_box(q, b);

    % Scalar objective comparison: candidate vs zero
    % phi(u) = g*u + (L/2)(u-uk)^2 + (alpha/2)u^2 + beta*|u|_0
    phi0 = 0 .* uk;  % same shape
    phi0 = (L/2) .* (uk.^2);  % since u=0

    phic = gk .* u_cand + (L/2) .* (u_cand - uk).^2 + ...
           (alpha/2) .* (u_cand.^2);

    % Add beta only when candidate is nonzero
    is_nz = abs(u_cand) > 0;
    phic(is_nz) = phic(is_nz) + beta;

    % Choose candidate only if it strictly improves phi
    % Otherwise choose zero (tie -> zero)
    u_new = zeros(size(uk));
    take_cand = phic < phi0;
    u_new(take_cand) = u_cand(take_cand);
end


% =========================
% Projection onto box
% =========================
function u = project_box(v, b)
    if isinf(b)
        u = v;
    else
        u = min(max(v, -b), b);
    end
end


% =========================
% Full objective
% =========================
function J = full_objective(u, fval, alpha, beta)
    J = fval + (alpha/2) * sum(u(:).^2) + beta * nnz(abs(u(:)) > 0);
end