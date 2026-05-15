function m = elementwise_mean(t, nodal_values)
% Mean of nodal_values over each triangle using nodal average

    m = (nodal_values(t(1,:)) + nodal_values(t(2,:)) + nodal_values(t(3,:))) / 3;
    m = m(:);
end