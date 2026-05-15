function [u1,u2,u3]=coort(T,t,p)
n=t(:,T);
u1=p(:,n(1));
u2=p(:,n(2));
u3=p(:,n(3));