function a=areat(T,t,p)
[u1,u2,u3]=coort(T,t,p);
a=det([u2(1)-u1(1) u3(1)-u1(1);u2(2)-u1(2) u3(2)-u1(2)])/2;