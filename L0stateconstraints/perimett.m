function peri=perimett(T,t,p)
[u1,u2,u3]=coort(T,t,p);
a=norm(u2-u1);
b=norm(u3-u1);
c=norm(u3-u2);
peri=a+b+c;
clear a b c
