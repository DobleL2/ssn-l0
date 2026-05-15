function A=lap_dirichlet(N)
D=[4*ones(N,1),-ones(N,2)];
A=kron(speye(N),spdiags(D,[0,-1,1],N,N))-spdiags(ones(N*N,2),[-N,N],sparse(N*N,N*N));

% D=[4*ones(N*N,1),-ones(N*N,4)]; % diagonales
% Izeros=N:mod(N,N*N):N*N-1; % indices donde las 2's diagonales = 0
% D(Izeros,2)=0; D(Izeros+1,3)=0;
% A=spdiags(D,[0,-1,1,-N,N],N*N,N*N);