function surf_pdecte(mesh,u)
% plot piecewise constant function in a triangular mesh
% pmmr
p=mesh.p;
t=mesh.t(1:3,:);
x=p(1,:);
y=p(2,:);
P=[x(t(:));y(t(:))];
T=reshape(1:size(P,2),[3 size(P,2)/3]);
% create random u for testing
%u=rand(size(P,2)/3,1);
tmp=[u';u';u'];
trisurf(T',P(1,:),P(2,:),tmp(:))

xmin = min(P(1,:));
xmax = max(P(1,:));
ymin = min(P(2,:));
ymax = max(P(2,:));
zmin = min(tmp(:));
zmax = max(tmp(:));

% porcentaje de margen
gap = 0.2;  % 20% de margen

dx = xmax - xmin;
dy = ymax - ymin;
dz = zmax - zmin;

xlim([xmin - gap*dx, xmax + gap*dx])
ylim([ymin - gap*dy, ymax + gap*dy])
zlim([zmin - gap*dz, zmax + gap*dz])

