function sigma_vm = compute_von_mises(sigma_elem)
% Compute von Mises stress
% Input: sigma_elem - M×3 matrix [sxx, syy, sxy]
% Output: sigma_vm   - M×1 vector
    sxx = sigma_elem(:,1);
    syy = sigma_elem(:,2);
    sxy = sigma_elem(:,3);
    sigma_vm = sqrt(sxx.^2 + syy.^2 - sxx.*syy + 3*sxy.^2);
end