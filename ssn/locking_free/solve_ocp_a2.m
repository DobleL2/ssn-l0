%
% Optimal control problem with L^1 penalization term and constraints on the control
%
% State equation (rope): Timoshenko beam equations
%
%
% u in Uad: Closed convex subset of L^2(0,1) (Distributed control)
%
% Optimal control problem:
%
%  Find u such that:
%      J(u)= inf_{v in Uad} J(v)=0.5*\|y(v)\|_{L^2(0,1) + (0.5)*\nu
%      \|v\|^2_{L^2(0,1) +  \beta*\|v\|_{L^1(0,1)}
%
%  Discretization leads to quadratic programming problem
%
%  Find u_h such that:
%      J_h(u_h)= inf_{v in Uad} J(v)=0.5*\|y_h(v_h)\|_{L^2(0,1) + \nu * o.5
%      \|v\|_{L^2(0,1) + \beta* \|v_h\|_{L^1(0,1)}




% Initialization
% --------------
clear all
%close all
%thickness parameter
t=0.01;                
F=[];
rho=7800;                  %% Densidad de masa.
E=2.1e11;%.1e11;                  %% Modulo de Young.

% Parameters
nu=0*1e-3;%0.00000001; %tikhonov parameter
eta=5e-7; %L1--norm parameter
gama=1e4;%regularization parameter
% Control pointwise contraints
lb=-Inf;%-110.05; % Lower bound
ub=Inf;%110.05; % Upper bound

% Family of meshes
Nel=300;%10*2.^[0:1:5];
Np=2*(Nel-1);
h=1/Nel;
xx=[0:h:1];
solow=[1:2:Np];

% Desired state
wd=sparse(Nel-1,1);
Od=sparse(Nel-1,1);
yd(solow)=wd;
yd([2:2:Np])=Od;

%projection Uh----> Vh

i1=[1:2:Np];
j1=[1:1:Nel-1];
s1=ones(1,Np/2);
i2=[1:2:Np];
j2=[2:1:Nel];
s2=ones(1,Np/2);
%        proj=sparse(i1,j1,s1,Np,Nel);%
proj=sparse(i1,j1,s1,Np,Nel)+sparse(i2,j2,s2,Np,Nel);


%%%%%%%%%%%%%%%%%%
% Stiffness and Mass matrices
%%%%%%%%%%%%%%%%%%%
[Sh,Mh,M]=eigenbeamreducida(Nel,t);

% Condiciones de Dirichlet
filcolel=[1 2 2*Nel+1 2*Nel+2];             %% w_1 theta_1 w_n theta_n nulas 
%filcolel=[1 2];
%filcolel=[1 2*N+1];                    %% w_1 w_n  nulas 
Sh(filcolel,:)=[];
Sh(:,filcolel)=[];
Mh(filcolel,:)=[];
Mh(:,filcolel)=[];

M(filcolel,:)=[];
M(:,filcolel)=[];


% Initial Matrix for BFGS
B=0.5*speye(Nel);
res=1;
iter=0;
b=zeros(length(Sh),1);
b(1:2:Np)=h.*sin(4*pi*[h:h:1-h]');
%b=h*ones(length(Sh),1);

%Initial value for the control
%uh=-h*[1:Nel];
uh=0*ones(Nel,1);
v=uh;
%uh()
eta=h*eta;
%v=h*uh;
while res >= 1e-4||iter<20%ter<30
    iter=iter+1
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % State Equation
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    %u1=sparse(Np,1);
    %u1(solow)=uh;
    [wh,Oh]=state_beam_res(Nel,h*proj*v/2,t,Sh,Mh,b);
    Eh(1:2:Np)=wh;
    Eh(2:2:Np)=Oh;
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Objective function evaluation
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Phi=(0.5)*(wh)'*
    Fk=evaluar_phi_res(Sh,Nel,v,Mh,nu,eta,t,b,M);
                     
    %(Sh,Nel,w,Mh,nu,eta,tt,b,M)
    F=[F,Fk];
    
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Adjoint Equation
    %%%%%%%%%%%%%%%%%%%%%%%%%%
    yh=sparse(Np,1);
    yh(solow)=wh;
    yh([2:2:Np])=Oh;
    [ph,qh]=adjoint_beam(Nel,yh,yd',t);
    %[ph,qh]=adjoint_beam(Nel,Mh*yh,yd',t);
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%
    % Regular component Gradient
    %%%%%%%%%%%%%%%%%%%%%%%%%%    
    Qh(1:2:Np)=ph;
    Qh(2:2:Np)=qh;
    aux=(nu)*(h*M*proj*v/2)+Qh';
    %aux1=aux(1:2:Np);
    %%%%%%%%%%%%%%%%%%%%%%%%
    % projection Vh ----> Uh
    Gf=(h/2)*proj'*(aux);
    
        
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % BFGS step
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    if iter >=2
        s0=v-vprev;
        r=Gf-Gfprev;
        t0=B*s0;
        B=B-1/(s0'*t0)*kron(t0',t0)+1/(s0'*r)*kron(r',r);
        
        %%%%%%%%%
        %curvatura
        %%%%%%%%%
        
        curv=s0'*r
    end
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        % Orthant direction
        %%%%%%%%%%%%%%%%%%%%%%%%
        for i=1:Nel
            if abs(v(i))>sqrt(eps)
                z(i)=sign(v(i));
            else
                if Gf(i)>eta
                    z(i)=-1;
                elseif Gf(i)<-eta
                    z(i)=1;
                else
                    z(i)=0;
                end
            end
        end
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Steepest descent direction
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        GPhi=Gf+eta*z';
        Act=find(z==0);
        GPhi(Act)=0;
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Projected Hessian matrix for nondiff. term
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        act1=abs(v)-1/gama;
        act2=spones(min(0,act1));
        act=1-act2;
        Act=spdiags(act,0,Nel,Nel);
        inact=1-act;
        Inact=spdiags(inact,0,Nel,Nel);
        mk=max(1,gama*abs(v));
        Dmi=spdiags(1./mk,0,Nel,Nel);
        
        q=gama*Dmi*v;
        nqp=abs(q);
        mqk=max(1,nqp);
        Dmqkin=spdiags(1./mqk,0,Nel,Nel);
        qp=Dmqkin*q;
        Dqp=spdiags(qp,0,Nel,Nel);
        Chp=Act.*Dmi.^2.*Dqp.*spdiags(v,0,Nel,Nel);
        
        Gamma_k=(eta*gama*spdiags(1./max(1,gama*abs(v)),0,Nel,Nel)-eta*(gama^2)*Chp);
        
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Descent direction
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        d=-(B+Gamma_k)\GPhi;
        
        
        %%%%%%%%%%%%%%%%%%%%%%%%
        % Line-search
        %%%%%%%%%%%%%%%%%%%%%%%%
        [s]=line_search_res(Sh,Mh,Nel,nu,eta,t,GPhi,v,d,z,b,M)
        %s=0.5;
     
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        % Update 
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        vprev=v;
        Gfprev=Gf;
        v=v+s*d;
        
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        % Admisible set projection
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        v=max(min(v,ub),lb);
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        %Orthant projection
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        for i=1:Nel
            if sign(v(i))==sign(z(i))
                v(i)=v(i);
            else
                v(i)=0;
            end
        end
        %condiciones de borde heredades del estado adjunto.
        %v(1)=0;
        %v(end)=0;
        %%%%%%%%%%%%%%%%%%%%%%%%%
        % Stopping criteria
        %%%%%%%%%%%%%%%%%%%%%%%
        res=norm(v-vprev)
        %res=norm(Gf,inf)
        
end
uh_l1=v;
%uh=(1/h)*v;
 [wh_l1,Oh]=state_beam_res(Nel,h*proj*uh_l1/2,t,Sh,Mh,b);
 plot((wh_l1));
 hold on
 
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Un-controlled state
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 [whsc,Ohsc]=state_beam_res(Nel,h*proj*sparse(Nel,1)/2,t,Sh,Mh,b);
 plot((whsc),'g');
 
 
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Distributed control BFGS
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
 % Initial Matrix for BFGS
B=0.5*speye(Nel);
res=1;
iter=0;
b=zeros(length(Sh),1);
b(1:2:Np)=h.*sin(4*pi*[h:h:1-h]');
%b=h*ones(length(Sh),1);

%Initial value for the control
%uh=-h*[1:Nel];
uh=0*ones(Nel,1);
v=uh;
%uh()
eta=h*eta;
%v=h*uh;
while res >= 1e-4||iter<20%ter<30
    iter=iter+1
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % State Equation
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    %u1=sparse(Np,1);
    %u1(solow)=uh;
    [wh,Oh]=state_beam_res(Nel,h*proj*v/2,t,Sh,Mh,b);
    Eh(1:2:Np)=wh;
    Eh(2:2:Np)=Oh;
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Objective function evaluation
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %Phi=(0.5)*(wh)'*
    Fk=evaluar_phi_res(Sh,Nel,v,Mh,nu,eta,t,b,M);
                     
    %(Sh,Nel,w,Mh,nu,eta,tt,b,M)
    F=[F,Fk];
    
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Adjoint Equation
    %%%%%%%%%%%%%%%%%%%%%%%%%%
    yh=sparse(Np,1);
    yh(solow)=wh;
    yh([2:2:Np])=Oh;
    [ph,qh]=adjoint_beam(Nel,yh,yd',t);
    %[ph,qh]=adjoint_beam(Nel,Mh*yh,yd',t);
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%
    % Regular component Gradient
    %%%%%%%%%%%%%%%%%%%%%%%%%%    
    Qh(1:2:Np)=ph;
    Qh(2:2:Np)=qh;
    aux=(nu)*(h*M*proj*v/2)+Qh';
    %aux1=aux(1:2:Np);
    %%%%%%%%%%%%%%%%%%%%%%%%
    % projection Vh ----> Uh
    Gf=(h/2)*proj'*(aux);
    
        
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % BFGS step
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    if iter >=2
        s0=v-vprev;
        r=Gf-Gfprev;
        t0=B*s0;
        B=B-1/(s0'*t0)*kron(t0',t0)+1/(s0'*r)*kron(r',r);
        
        %%%%%%%%%
        %curvatura
        %%%%%%%%%
        
        curv=s0'*r
    end
        
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Descent direction
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        d=-(B)\Gf;
        
        
        %%%%%%%%%%%%%%%%%%%%%%%%
        % Line-search
        %%%%%%%%%%%%%%%%%%%%%%%%
        [s]=line_search_res_l2(Sh,Mh,Nel,nu,eta,t,Gf,v,d,b,M)
        %s=0.5;
     
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        % Update 
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        vprev=v;
        Gfprev=Gf;
        v=v+s*d;
        
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        % Admisible set projection
        %%%%%%%%%%%%%%%%%%%%%%%%%%
        v=max(min(v,ub),lb);
        
        
        %%%%%%%%%%%%%%%%%%%%%%%%%
        % Stopping criteria
        %%%%%%%%%%%%%%%%%%%%%%%
        %res=norm(v-vprev)
        res=norm(Gf,inf)
        
end
uh_l2=v;
%uh=(1/h)*v;
 [wh_l2,Oh]=state_beam_res(Nel,h*proj*uh_l2/2,t,Sh,Mh,b);
 plot((wh_l2),'r')
 hold off
 figure(2);plot(uh_l1);hold on;plot(uh_l2,'r');hold off