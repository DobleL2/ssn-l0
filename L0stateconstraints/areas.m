function a=areas(t,p)
[~,n_tri]=size(t);
a=sparse(zeros(n_tri,1));
for i=1:n_tri
    a(i)=areat(i,t,p);
end