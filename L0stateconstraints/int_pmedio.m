function [M,I]=int_pmedio(n)
%function I=int_pmedio(f,n)
h=1/(n+1);
ex=ones(1,n-2);
a=[1/4, 1/2*ex,1/4];
r=[1/2, ex,1/2];
c=kron(r', ex);
t=reshape(c,[n*(n-2),1]);
v=[a t' a];
I=h^2*v';
M=spdiags(I,0,n*n,n*n);
end
