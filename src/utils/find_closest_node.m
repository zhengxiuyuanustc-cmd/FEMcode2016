% Simple nearest node finder
function nid = find_closest_node(nodes, x0, y0)
    dist2 = (nodes(:,1)-x0).^2 + (nodes(:,2)-y0).^2;
    [~, nid] = min(dist2);
end
