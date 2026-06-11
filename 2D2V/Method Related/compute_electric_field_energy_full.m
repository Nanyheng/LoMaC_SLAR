function E_energy = compute_electric_field_energy_full(grid, E_field)
%COMPUTE_ELECTRIC_FIELD_ENERGY Compute the total electric field energy from 
% HT-represented electric field components.

    % Initialize energy accumulator
    E_energy = 0;

    % Accumulate energy from each component: ||E_d||²
    for d = 1: grid.d_x
        % ht.norm returns the Frobenius norm of the HT tensor
        E_energy = E_energy + sum(E_field{d}(:).^2);
    end

    % Multiply by 1/2 * dx * dy *(dz) to get total energy
    E_energy = 0.5*prod(grid.h_mesh(grid.x_modes))*E_energy;

end