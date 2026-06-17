function F = apply_point_load(F, nodes, pos, force_vec)
% Apply a concentrated force at the node closest to the specified position
% Input:
%   F         : 2N×1 current load vector
%   nodes     : N×2
%   pos       : [x0, y0] coordinates of the application point
%   force_vec : [Fx, Fy] force vector
% Output:
%   F         : updated load vector

    dist2 = (nodes(:,1)-pos(1)).^2 + (nodes(:,2)-pos(2)).^2;
    [~, nid] = min(dist2);
    % degree-of-freedom mapping
    dof_x = 2*nid - 1;
    dof_y = 2*nid;
    F(dof_x) = F(dof_x) + force_vec(1);
    F(dof_y) = F(dof_y) + force_vec(2);
end