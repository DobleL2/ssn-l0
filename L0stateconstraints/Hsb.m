function U = Hsb(q, s, b, tol)
%HSB  Set-valued mapping H_{s,b}(q) from Definition 3.6.
%
%   U = Hsb(q, s, b)
%   U = Hsb(q, s, b, tol)
%
% INPUTS:
%   q   : scalar
%   s   : positive scalar
%   b   : positive scalar
%   tol : numerical tolerance (optional)
%
% OUTPUT:
%   U   : column vector containing all values in H_{s,b}(q)
%
% Example:
%   U = Hsb(1.2, 1, 2)

    if nargin < 4
        tol = 1e-12;
    end

    % Basic checks
    if ~isscalar(q) || ~isscalar(s) || ~isscalar(b)
        error('q, s, and b must be scalars.');
    end
    if s <= 0 || b <= 0
        error('s and b must be strictly positive.');
    end

    tau = sqrt(2*s);
    m   = max(b, b/2 + s/b);

    U = [];

    % Condition 1: u = -b and q <= -m
    if q <= -m + tol
        U(end+1) = -b;
    end

    % Condition 2: u = b and q >= m
    if q >= m - tol
        U(end+1) = b;
    end

    % Condition 3: u = q and tau <= |q| <= b
    if (abs(q) >= tau - tol) && (abs(q) <= b + tol)
        U(end+1) = q;
    end

    % Condition 4: u = 0, b <= tau, and |q| <= b/2 + s/b
    if (b <= tau + tol) && (abs(q) <= (b/2 + s/b) + tol)
        U(end+1) = 0;
    end

    % Condition 5: u = 0, b >= tau, and |q| < tau
    if (b >= tau - tol) && (abs(q) < tau - tol)
        U(end+1) = 0;
    end

    % Remove duplicates caused by overlapping conditions
    U = unique(round(U(:), 12));
end