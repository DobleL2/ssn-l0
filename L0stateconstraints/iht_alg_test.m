clear
clc

load mesh1.mat
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');
[meshdata.p,meshdata.e,meshdata.t] = refinemesh(meshdata.g,meshdata.p,meshdata.e,meshdata.t,'regular');


beta=0.01;
alpha=0.01;

tol=1e-10;
yd=@(x,y)(10*x.*sin(5*x).*cos(7*y));

epsilon1=1e-4;
Yd=check_function(yd,meshdata.p);
tic;

L = 1e-5;
b = 4;

% Initialize the solution vector

j = 0;

[ar,~, ~, ~] = pdetrg(meshdata.p,meshdata.t);

k=length(meshdata.p);
m=length(meshdata.t);
[K,M] = assema(meshdata.p,meshdata.t,1,1,1);
LAP = K;
Int10 = interpL1L0(meshdata);
[Npc, M00] = massL0toL1(meshdata);
DCnodes = meshdata.e(1,:);
LAP = bnodes(meshdata.e,K,1);    
    
u = sparse(m,1); 

bu = Npc*u; 
bu(DCnodes)=0;

y=LAP\bu;        
    
byyd = M*(y-Yd); %lado derecho a partir de byyd
byyd(DCnodes)=0;    
phi =LAP\byyd;
z = Int10*phi;

Cost=(0.5)*(y-Yd)'*M*(y-Yd)+(alpha/2)*(u'*M00*u) + beta*sum(ar' .* (abs(u) > 1e-10));

 DATA = [sum(u==0),  Cost ];

while j<= 100     
    
    u_ant = u;
    bu = Npc*u; 
    bu(DCnodes)=0;

    y=LAP\bu;        
    
    byyd = M*(y-Yd); %lado derecho a partir de byyd
    byyd(DCnodes)=0;    
    phi =LAP\byyd;
    z = Int10*phi;

    for i = 1:m        
        u(i) = Hsb((1/(L+alpha))*(L*u(i)-z(i)), beta/(L+alpha), b);
    end   
    
     C = (0.5)*(y-Yd)'*M*(y-Yd) + (alpha/2)*(u'*M00*u) + beta*sum(ar' .* (abs(u) > 1e-10));
    Cost = [Cost; C];
    DATA = [DATA; sum(u==0), C];

    Rownames = string(0:size(DATA,1)-1);
    Colnames = {'sparse','Cost'};
    shownicely(Rownames, Colnames, DATA)
    
    if ((u-u_ant)'*M00*(u-u_ant))<=1e-10
        break
    end

    j = j + 1;


end