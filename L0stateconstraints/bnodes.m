function M=bnodes(e,M,val)
E=e(1,:);
n=length(E);
N=size(M);
for i=1:n
    M(E(i),:)=sparse(1,N(2));
    M(E(i),E(i))=val;
end
