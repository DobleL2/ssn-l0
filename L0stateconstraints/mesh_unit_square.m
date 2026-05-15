function [coords, tris, boundary] = mesh_unit_square(N)
%MESH_UNIT_SQUARE  Malla uniforme de [0,1]^2 con 2 triangulos por celda.

    xs = linspace(0,1,N+1);
    ys = linspace(0,1,N+1);

    % nodos: index(i,j) = i + (N+1)*(j-1), con i,j iniciando en 1
    [X,Y] = meshgrid(xs, ys);
    coords = [X(:), Y(:)];
    nNodes = size(coords,1);

    tris = zeros(2*N*N, 3);
    t = 0;

    for j = 1:N
        for i = 1:N
            n00 = i     + (N+1)*(j-1);
            n10 = (i+1) + (N+1)*(j-1);
            n01 = i     + (N+1)*j;
            n11 = (i+1) + (N+1)*j;

            % T1: (n00, n10, n11)
            t = t + 1;
            tris(t,:) = [n00, n10, n11];

            % T2: (n00, n11, n01)
            t = t + 1;
            tris(t,:) = [n00, n11, n01];
        end
    end

    % frontera
    x = coords(:,1); y = coords(:,2);
    tol = 1e-14;
    boundary = (abs(x-0)<tol) | (abs(x-1)<tol) | (abs(y-0)<tol) | (abs(y-1)<tol);
end
