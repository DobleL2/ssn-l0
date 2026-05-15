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

f1=figure
set(f1, 'Position', [100, 100, 600, 600])
colormap white
%surf(x,y,Zb)
surf(xg,yg,vg1,'EdgeColor',[0.24705882370472 0.24705882370472 0.24705882370472])
hold on
surf(xg,yg,vg2,'EdgeColor',[0.24705882370472 0.24705882370472 0.24705882370472])
hold off
%camlight
view(-15.1,62)
%gmask = 
f2=figure
set(f2, 'Position', [100, 100, 600, 600])
axes1 = axes('Parent',f2,...
    'Position',[0.13 0.13 0.75 0.75]);
hold(axes1,'on');
colormap white
surf(xg,yg,vg1,'Parent',axes1,'EdgeColor',[0.24705882370472 0.24705882370472 0.24705882370472])
hold on
surf(xg,yg,vg2,'EdgeColor',[0.24705882370472 0.24705882370472 0.24705882370472], 'FaceColor',[0.9 0.9 0.9])
hold off
%camlight
view(2)