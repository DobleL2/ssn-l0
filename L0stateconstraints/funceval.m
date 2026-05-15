 function Zin=funceval(f,N)
% N nodos internos 
%no considera los nodos frontera 
h=1/(N+1);
x=0:h:1;
y=x;
for i=1:N+2
    for j=1:N+2
        Z(i,j)=feval(f,x(i),y(j));
        %[x(i) y(j)  Z(i,j)];
    end
end
Zin=Z(2:N+1,2:N+1);