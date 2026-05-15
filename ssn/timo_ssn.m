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
        beta=1.0000e-04;       %L0 penalization
        epsilon1=1e-4;         %smoothing threshold for L0
        % control constraints
        %lb=-1.485; % Lower bound
        %ub=110.05; % Upper bound
        lb=-11.05; % Lower bound constraint
        ub=11.05;  % Upper bound constraint
        b=zeros(Np,1);
        b([1:2:Np])=h;%*sin(4*pi*[h:h:1-h]');%*sin(pi*[h:h:1-h]');

% L0 penalty parameters
% ----------------------
        c1  = 15;
        c2  = 15;
        wo  = sqrt(2*beta*nu);   % sparsity threshold: |u| < wo implies u=0
        jo  = sqrt(2*beta/nu);   % L0 correction factor in effective control
        a_box = lb + jo;         % modified lower bound for box constraint
        b_box = ub - jo;         % modified upper bound for box constraint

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
        Iu=speye(Nel,Nel);

% Newton Semi-Smooth (L0 penalization)
% -------------------------------------

        while res >= 5e-6
            iter=iter+1;

            % Active sets: L0 sparsity (S) and box constraints (C)
            % ------------------------------------------------------
            % S identifies components where the control is nonzero (sparsity active set)
            % C identifies components where the box constraint is active
            as1 = uh + c1*(lam - wo) > 0;
            as2 = uh + c1*(lam + wo) < 0;
            S   = spdiags(as1+as2, 0, Nel, Nel);
            NS  = Iu - S;

            as3 = uh - b_box + c2*(lam - wo) > 0;
            as4 = uh - a_box + c2*(lam + wo) < 0;
            C   = spdiags(as3+as4, 0, Nel, Nel);

            % Generalized derivative of the L0 effective control u -> u + jo*signeps(u)
            % XS = I + jo * d(signeps)/du, with linear interpolation in (-eps1, eps1)
            X2  = abs(uh) < epsilon1;
            XS  = Iu + jo*spdiags(X2/epsilon1, 0, Nel, Nel);

            % Generalized Newton Derivative
            % -----------------------------
            %
            %        yh                  uh              pqh             lam
            G=[ Sh               -(h*proj)*XS        sparse(Np,Np)   sparse(Np,Nel);...
                sparse(Nel,Np)   nu*speye(Nel,Nel)   proj'           speye(Nel,Nel);...
                -h*E             sparse(Np,Nel)      Sh              sparse(Np,Nel);...
                sparse(Nel,Np)   NS+C                sparse(Nel,Np)  -c1*S+c2*C    ];

            % Right hand side
            % ---------------
            yh1=sparse(Np,1);
            yh1(1:2:Np)=yh(1:2:Np);
            F=[ Sh*yh - h*proj*(uh + jo*signeps(uh,epsilon1)) - b;...
                nu*uh + proj2*pqh(solow) + lam;...
                Sh*pqh - h*yh1;...
                uh - max(0,uh+c2*(lam-wo)) - min(0,uh+c2*(lam+wo)) ...
                   + max(0,(uh-b_box)+c2*(lam-wo)) + min(0,(uh-a_box)+c2*(lam+wo)) ];

            U=G\-F;

            u_old=uh; y_old=yh; pq_old=pqh; lam_old=lam;

            % Update the solution
            % -------------------
            yh  = y_old  + U(1:Np,:);
            uh  = u_old  + U(Np+1:Np+Nel,:);
            pqh = pq_old + U(Np+Nel+1:2*Np+Nel,:);
            lam = lam_old + U(2*Np+Nel+1:end,:);
            res = sqrt((y_old-yh)'*Mh*(y_old-yh)) + norm(u_old-uh) + sqrt((pq_old-pqh)'*Mh*(pq_old-pqh));
            iter
        end

% Actual (effective) control and cost evaluation
% -----------------------------------------------
uho = uh + jo*signeps(uh, epsilon1);
y   = Sh\(h*proj*uho + b);
wt  = y(1:2:Np);
Ot  = y(2:2:Np);
Phi1 = (0.5)*(wt)'*(Mh(1:2:Np,1:2:Np)/h)*(wt) + (nu/2)*(uho'*uho) + beta*sum(uho~=0)
iter

function s = signeps(u, epsilon1)
    s = sign(u);
    Idxeps = abs(u) <= epsilon1;
    s(Idxeps) = u(Idxeps)/epsilon1;
end


