function peris=perimegt(t,p)
[~,n_tri]=size(t);
peris=sparse(zeros(n_tri,1));
for i=1:n_tri
    peris(i)=perimett(i,t,p);
end
