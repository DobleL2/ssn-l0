function graficar(z,N)
Z=reshape(z,N,N);
N=length(Z);
Zb=zeros(N+2);
Zb(2:end-1,2:end-1)=Z;
h=1/(N+1);
x=0:h:1;
y=x;
whos x y Zb
[xg,yg]=meshgrid(x,y);
gmask = abs(Zb) < eps;
vg1 = nan(size(xg));
vg2 = nan(size(xg));
vg1(gmask) = Zb(gmask);
vg2(~gmask) = Zb(~gmask);
%surf(x,y,Zb)
surf(xg,yg,vg1,'EdgeColor','none')
hold on
surf(xg,yg,vg2,'EdgeColor','none')
hold off
%camlight
view(-15.1,62)
%gmask = 