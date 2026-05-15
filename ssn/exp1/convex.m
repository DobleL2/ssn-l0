%
% Optimal control problem with constraints on the control
%
% State equation (rope): Timoshenko beam equations
%
% 
% u in Uad: Closed convex subset of L^2(0,1) (Distributed control)
%
% Optimal control problem: 
%
%  Find u such that:
%      J(u)= inf_{v in Uad} J(v)=0.5*\|y(v)\|_{L^2(0,1) + \nu \|v\|_{L^2(0,1) 
%
%  Discretization leads to quadratic programming problem
%
%  Find u_h such that:
%      J_h(u_h)= inf_{v in Uad} J(v)=0.5*\|y_h(v_h)\|_{L^2(0,1) + \nu * o.5 \|v\|_{L^2(0,1) 
% 

clc
clear
close all

%thickness parameter
tt=0.0001;

% Family of meshes
Nel_v=10*2.^[0:1:5];
imax=length(Nel_v);


% L_2(0,1) error
L2error_uh=zeros(imax-1,1);

ufin=[];
ufin2=[];



for iter=[0:1:imax-1]
%     iter=0
    Nel=Nel_v(iter+1);
    Np=2*(Nel-1);
    h=1/Nel;
    xx=[0:h:1];
    solow=[1:2:Np];
    % Convergence tolerance for quadprog
    tolu=1e-14;
    tolJ=1e-14;
    
    % Parameters
    nu=0.000001;
    % Control pointwise contraints
    lb=-110.05; % Lower bound
    ub=110.05; % Upper bound
%        lb=-sin(pi*alpha); % Lower bound
%     ub=sin(pi*alpha); % Upper bound
 
    % State equation matrices
    % Stiffness matrix
    % Mass matrix (piecewise linear basis)
    Sh=[];
    
    [Sh,Mh] = eigenbeamreducida(Nel,tt);
    filcole1=[1 2 2*Nel+1 2*Nel+2];            %% dirichlet w_1 theta_1 w_n theta_n nulas 
     Sh(filcole1,:)=[];
     Sh(:,filcole1)=[];
     Mh(filcole1,:)=[];
     Mh(:,filcole1)=[];
     Mhw=Mh(solow,solow);
    
  
    % Mass matrix (piecewise constant basis)
    Mu=h*speye(Nel,Nel); 
 
   
    % Projection Uh ---> Vh
        % Uh is piecewise constant
        i1=[1:2:Np];
        j1=[1:1:Nel-1];
        s1=ones(1,Np/2);
        i2=[1:2:Np];
        j2=[2:1:Nel];
        s2=ones(1,Np/2);
%        proj=sparse(i1,j1,s1,Np,Nel);%
        proj=sparse(i1,j1,s1,Np,Nel)+sparse(i2,j2,s2,Np,Nel);
%        proj=(h/2)*proj;
        
    
    
    % Primary source ()
    b=zeros(Np,1);
    b([1:2:Np])=h;%*sin(pi*[h:h:1-h]');
    
       
    % Discrete quadratic programming problem
    C1=Sh\(h*proj*speye(Nel)/2);
    C=C1(solow,:);
    H=C1'*Mh*C1+nu*Mu;   
    y01=Sh\b;
    y0=y01(solow);
    
    f=C1'*Mh*y01;
    
    % Constraints (pointwise controls): LB=lower bound, UB=upper bound
    LB=lb*ones(Nel,1);
    UB=ub*ones(Nel,1);
    
    % Quadratic solver options
    Options=optimset('TolX',tolu,'TolFun',tolJ);
    % Using interpolation of exact solution as first iterant
    uh=-h*[1:Nel];
    %
    [uh,fval,exitflag]=quadprog(H,f,[],[],[],[],LB,UB,uh,Options);
    exitflag

    %     %solution of the adjoint equation
    y=sum((C1*diag(uh))')'; 
    %an other way...    
    y2=Sh\(h*proj*uh/2);
    y2([1:2:Np])=y2([1:2:Np]); %*sin(pi*[h:h:1-h]');
    y2([2:2:Np])=tt^2/12*y2([2:2:Np]);
    
%   is the same!
%   figure
%   plot(xx,[0;y(solow);0],'r-.') %adjoint solution

    y=Sh\(b+h*proj*uh/2);

    figure
    plot(xx,[0;y(solow);0],'r-.') %adjoint solution
    hold on 
    plot(xx,[0;y2(solow);0],'b-.')
    
%      hold on
%      plot(xx,[0;y2(solow);0],'b-.') %adjoint solution

    % Primary source ()
    ba=zeros(Np,1);
    ba([1:2:Np])=y([1:2:Np]); %*sin(pi*[h:h:1-h]');
    ba([2:2:Np])=tt^2/12*y([2:2:Np]);
    
    p0=Sh\(h*ba);
    p0w=p0(solow);
    
    p=[0;p0(solow);0];
    
    figure
    plot(xx,[0;p0(solow);0],'g-.') %adjoint solution
    
 for i=1:Np/2+1
     mm=-(p(i+1)+p(i))/(2*nu);
     if mm>ub
         uhh(i)=ub;
     elseif mm<lb
         uhh(i)=lb;
     else
         uhh(i)=mm;
     end
 end
 
% pp=-proj'*p0/(nu);
% ppk=[-1\nu*p0w' 0];
% %pp=-[0;p0(solow);0]./nu;
% %    plot(xx,[0;p;0],'g-.') %adjoint solution
%  for i=1:Nel
%      if pp(i)>ub
%          uhh(i)=ub;
%      elseif pp(i)<lb
%          uhh(i)=lb;
%      else
%          uhh(i)=pp(i);
%      end
%  end
    
    
%     
for i=0:Nel-1
upaso([i*Nel_v(imax)/Nel+1:(i+1)*Nel_v(imax)/Nel])=uh(i+1);
upaso2([i*Nel_v(imax)/Nel+1:(i+1)*Nel_v(imax)/Nel])=uhh(i+1);
end    
ufin=[ufin; upaso];
ufin2=[ufin2; upaso2];
h_convex(iter+1)=h;
    %
   % Graphs
   %
    figure
    plot(xx,[0;y0;0],'r-.') %without control

   % Graph of the optimal control founded
    figure;
        bar([h/2:h:1],uh);
        title('Distributed optimal control u. Piecewise constant')
        legend('Piecewise constant')
% %    % Graph of the optimal control founded
    figure;
        bar([h/2:h:1],uhh,'r');
        title('Distributed optimal control u. Postprocecing')
        legend('Piecewise constant')
   % Graph of the optimal control founded
%     figure;
%         bar([h/2:h:1],pp([1:size(p,1)])','g');
%         title('Solution of the dual problem')
%         legend('Piecewise constant')
        
pause
end

    % L_2(0,1) error computation
    
    for i=1:imax-1
        err=(ufin(i,:)-ufin(imax,:)).^2;
        err2=(ufin2(i,:)-ufin2(imax,:)).^2;
        L2error_uh(i)=sqrt(h*sum(err));
        L2error_uhh(i)=sqrt(h*sum(err2));
    end
        


% log-log graphs
figure
loglog(h_convex(1:imax-1),L2error_uh,'r*-');
hold on
 loglog([h_convex(1) h_convex(1)/2^(length(h_convex)/2)],[L2error_uh(1) L2error_uh(1)/2^(length(h_convex)/2)],'k-.')
 loglog([h_convex(1) h_convex(1)/2^(length(h_convex)/2)],[L2error_uh(1) L2error_uh(1)/2^(1.5*length(h_convex)/2)],'k--')
 loglog([h_convex(1) h_convex(1)/2^(length(h_convex)/2)],[L2error_uh(1) L2error_uh(1)/2^(2*length(h_convex)/2)],'k-')
legend('Convex','h','h^{1.5}','h^2')
title('L_2(0,1) convergence study Uh')

% log-log graphs
figure
loglog(h_convex(1:imax-1),L2error_uhh,'g*-');
hold on
 loglog([h_convex(1) h_convex(1)/2^(length(h_convex)/2)],[L2error_uhh(1) L2error_uhh(1)/2^(length(h_convex)/2)],'k-.')
 loglog([h_convex(1) h_convex(1)/2^(length(h_convex)/2)],[L2error_uhh(1) L2error_uhh(1)/2^(1.5*length(h_convex)/2)],'k--')
 loglog([h_convex(1) h_convex(1)/2^(length(h_convex)/2)],[L2error_uhh(1) L2error_uhh(1)/2^(2*length(h_convex)/2)],'k-')
legend('Convex','h','h^{1.5}','h^2')
title('L_2(0,1) superconvergence study Uhh???????????')
