function [M01,M00]= massL0toL1(gt)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%M = massL0L1(gt)                           %
% Mass matrix of finite elemnts             %
% discretization with constant finite       %
% elements tested by linear test functions. %
% Needed if using  constant Ansatz-functions%
% for  discretization  of RHS.              %
% PDE reads now                             %
% (K+massL1L1y+Q)*y = massL0L1*u            %  
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[ar,a1,a2,a3]=pdetrg(gt.p,gt.t) ;
for k=1:length(gt.t(1,:)),gt.t([1:3],k);
    M01(gt.t([1:3],k),k)=ar(k)/3;
end

M00 = spdiags(ar',0,length(ar),length(ar));