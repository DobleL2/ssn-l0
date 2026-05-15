function [Ke, Area] = local_stiffness_P1(xy)
%LOCAL_STIFFNESS_P1  Rigidez local 3x3 para triangulo P1.
%
% Ke = (1/(4A)) * (b*b' + c*c')
% b = [y2-y3; y3-y1; y1-y2]
% c = [x3-x2; x1-x3; x2-x1]

    x1 = xy(1,1); y1 = xy(1,2);
    x2 = xy(2,1); y2 = xy(2,2);
    x3 = xy(3,1); y3 = xy(3,2);

    detJ = (x2-x1)*(y3-y1) - (x3-x1)*(y2-y1);
    Area = 0.5 * abs(detJ);

    if Area <= 0
        error('Triangulo degenerado (Area <= 0).');
    end

    b = [y2-y3; y3-y1; y1-y2];
    c = [x3-x2; x1-x3; x2-x1];

    Ke = (b*b.' + c*c.') / (4*Area);
end
