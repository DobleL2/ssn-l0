function L = neumann_laplacian(n)
    % Constructs a sparse matrix for the 2D Laplacian operator on an n x n grid
    % with homogeneous Neumann boundary conditions.neum   

    % Construct the 1D Laplacian matrix with Neumann BCs
    e = ones(n, 1);               % Vector of ones
    D = spdiags([-e 2*e -e], -1:1, n, n);  % Centered difference for interior points
    D(1, 1) = 1;  % Adjust for Neumann BC on the left boundary
    D(n, n) = 1;  % Adjust for Neumann BC on the right boundary

    % Construct the 2D Laplacian as a Kronecker product
    I = speye(n);                % Identity matrix for 2D structure
    L = kron(I, D) + kron(D, I); % 2D Laplacian operator with Neumann BCs
end
