function [h,pos]=meshsize(gt)
t=gt.t(:,1);
p=gt.p;

[h,pos]=max(full(areas(t,p)./perimegt(t,p)));
clear p t;
