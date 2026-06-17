function [sigma1, sigma2, theta] = compute_principal_stresses(sigma_elem)
% Compute principal stresses and principal direction angle for each element
% Input: sigma_elem - M×3 matrix [sxx, syy, sxy]
% Output:
%   sigma1 : M×1 maximum principal stress (σ1 ≥ σ2)
%   sigma2 : M×1 minimum principal stress
%   theta  : M×1 principal direction angle (radians), angle between σ1 and x-axis (-π/2, π/2)

    sxx = sigma_elem(:,1);
    syy = sigma_elem(:,2);
    sxy = sigma_elem(:,3);
    avg = (sxx + syy) / 2;
    R = sqrt(((sxx - syy)/2).^2 + sxy.^2);
    sigma1 = avg + R;
    sigma2 = avg - R;
    theta = 0.5 * atan2(2*sxy, sxx - syy);   % returns angle of σ1
end