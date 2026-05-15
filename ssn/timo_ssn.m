%%clc
clear all
%close all

% Parameters
% ----------

        tt=0.001; %thickness parameter
        Nel=500;  %nmber of elements
        Np=2*(Nel-1); % number of internal nodes X 2
        h=1/Nel;      % size of the mesh
        xx=[0:h:1];   % discrete domain
        solow=[1:2:Np]; % index set for first state variable only
        nu=0.01;     %L2 penalization
        eta=1.0000e-04;        %L1 penalization
        % control 0.constraints
        %lb=-1.485; % Lower bound
        %ub=110.05; % Upper bound
        lb=-11.05; % Lower bound constraint
        ub=11.05; % Upper bound constraint            % Primary source ()
        b=zeros(Np,1);
        b([1:2:Np])=h;%*sin(4*pi*[h:h:1-h]');%*sin(pi*[h:h:1-h]');

% Mass & Stiffness matrices (piecewise linear basis)
% --------------------------------------------------

        [Sh,Mh] = eigenbeamreducida(Nel,tt); % Matriz de Masa y de rigidez para el problema de Timoshenko
        %Sh=Sh-((frecuencia)^2)*Mh;
        filcole1=[1 2 2*Nel+1 2*Nel+2]; % dirichlet w_1 theta_1 w_n theta_n nulas
        Sh(filcole1,:)=[];
        Sh(:,filcole1)=[];
        Mh(filcole1,:)=[];
        Mh(:,filcole1)=[];
        Mhw=Mh(solow,solow);
        Mu=h*speye(Nel,Nel); % Mass matrix (piecewise constant basis)
        
        % Projection Uh ---> Vh
        % Uh is piecewise constant
        i1=[1:2:Np];
        j1=[1:1:Nel-1];
        s1=ones(1,Np/2);
        i2=[1:2:Np];
        j2=[2:1:Nel];
        s2=ones(1,Np/2);
        %proj=sparse(i1,j1,s1,Np,Nel);%
        proj=sparse(i1,j1,s1,Np,Nel)+sparse(i2,j2,s2,Np,Nel);
        proj=(1/2)*proj;

        
        iter=0; res=1;
        uh=ones(Nel,1);
        yh=sparse(Np,1);
        pqh=sparse(Np,1);

        lam=sparse(Nel,1);
        E=speye(Np,Np);
        E(:,2:2:Np)=0;%E(:,2:2:Np)*(tt^2/12);
        proj2=speye(Nel,Np/2);
        spdiags(ones(Nel,1),-1,proj2);

% Newton Semi-Smooth
% ------------------

        while res >= 5e-6
            %for i=1:200
            iter=iter+1;

            ACT1=spdiags(spones(max(0,uh+1/nu*(lam-eta))),0,Nel,Nel);
            ACT2=spdiags(spones(min(0,uh+1/nu*(lam+eta))),0,Nel,Nel);
            ACTa=spdiags(spones(max(0,uh-ub+1/nu*(lam-eta))),0,Nel,Nel);
            ACTb=spdiags(spones(min(0,uh-lb+1/nu*(lam+eta))),0,Nel,Nel);
            ACT=ACT1+ACT2+ACTa+ACTb;

            % Generalized Newton Derivative
            % -----------------------------
            
            G=[ Sh               -(h*proj)           sparse(Np,Np)   sparse(Np,Nel);...
                sparse(Nel,Np)   nu*speye(Nel,Nel)   proj'           speye(Nel,Nel);...
                -h*E             sparse(Np,Nel)      Sh              sparse(Np,Nel);...
                sparse(Nel,Np)   speye(Nel,Nel)-ACT  sparse(Nel,Np)  -(1/nu)*ACT];
            
            % Right hand side 
            % ---------------
            yh1=sparse(Np,1);
            yh1(1:2:Np)=yh(1:2:Np);
            F=[Sh*yh-h*proj*uh-b;...
                nu*uh+proj2*pqh(solow)+lam;...
                Sh*pqh-h*yh1;...
                uh-max(0,uh+1/nu*(lam-eta))-min(0,uh+1/nu*(lam+eta))+ max(0,uh-ub+1/nu*(lam-eta)) + min(0,uh-lb+1/nu*(lam+eta)) ];

            U=G\-F;

            u_old=uh;    y_old=yh; pq_old=pqh; lam_old=lam;
            
            % Update the solution
            % -------------------
            yh=y_old+U(1:Np,:);
            uh=u_old+U(Np+1:Np+Nel,:);
            pqh=pq_old+U(Np+Nel+1:2*Np+Nel,:);
            lam=lam_old+U(2*Np+Nel+1:end,:);
            res = sqrt((y_old-yh)'*Mh*(y_old-yh)) + norm(u_old-uh) + sqrt((pq_old-pqh)'*Mh*(pq_old-pqh))
            iter
        end
y = Sh\(h*proj*uh + b);
    wt=y(1:2:Np);
    Ot=y(2:2:Np);
Phi1=(0.5)*(wt)'*(Mh(1:2:Np,1:2:Np)/h)*(wt)+(nu/2)*(uh'*uh)+eta*sum(abs(uh))
iter


