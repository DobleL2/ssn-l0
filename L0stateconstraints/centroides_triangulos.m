function [centroides, tri_indices, tri_vertices] = centroides_triangulos(mesh)
%CENTROIDES_TRIANGULOS Calcula los centroides de todos los triángulos
% de una malla triangular tipo PDE Toolbox.
%
% Entradas:
%   mesh : estructura con al menos
%          mesh.p -> matriz 2 x Nnodos
%          mesh.t -> matriz con conectividad; las 3 primeras filas
%                    contienen los nodos de cada triángulo
%
% Salidas:
%   centroides  : matriz Nt x 2, donde cada fila es [cx, cy]
%   tri_indices : vector columna Nt x 1 con el índice del triángulo
%   tri_vertices: matriz Nt x 3 con los nodos de cada triángulo
%
% Ejemplo:
%   [C, ind, verts] = centroides_triangulos(mesh);

    % Verificaciones básicas
    if ~isfield(mesh, 'p') || ~isfield(mesh, 't')
        error('La estructura mesh debe contener los campos p y t.');
    end

    p = mesh.p;
    t = mesh.t;

    if size(p,1) ~= 2
        error('Se esperaba que mesh.p tuviera tamaño 2 x N.');
    end

    if size(t,1) < 3
        error('Se esperaba que mesh.t tuviera al menos 3 filas.');
    end

    % Solo las primeras 3 filas de t corresponden a los nodos del triángulo
    tri_vertices = t(1:3, :)';   % Nt x 3
    Nt = size(tri_vertices, 1);

    centroides = zeros(Nt, 2);
    tri_indices = (1:Nt)';

    for k = 1:Nt
        nodos = tri_vertices(k, :);

        % Coordenadas de los 3 vértices
        x1 = p(1, nodos(1)); y1 = p(2, nodos(1));
        x2 = p(1, nodos(2)); y2 = p(2, nodos(2));
        x3 = p(1, nodos(3)); y3 = p(2, nodos(3));

        % Centroide = promedio de los vértices
        centroides(k,1) = (x1 + x2 + x3)/3;
        centroides(k,2) = (y1 + y2 + y3)/3;
    end
end