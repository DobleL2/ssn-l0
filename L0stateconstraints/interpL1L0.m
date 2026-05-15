function Int = interpL1L0(mesh)
nt =length(mesh.t);
np =length(mesh.p); 
Int = sparse(nt,np);
for i =1:nt
    Int(i,mesh.t(1:3,i))=1/3;
end
