function g_full = genchirp(fmin, fmax, tsweep, tseg, maxGrad, maxSlew)

    % create gradient chirp
    chirp_phase = @(t) 2 * pi * fmin * tsweep / log(fmax / fmin) * ...
        ((fmax / fmin).^(t / tsweep) - 1);
    carrier_d1_mag = @(t) 2*pi*fmin*(fmax/fmin).^(t/tsweep); % analytical 1st derivative (magnitude)
    chirp_env = @(t) min(maxSlew ./ carrier_d1_mag(t), maxGrad);

    % cycle completion waveform
    ringdown_phase = @(t) chirp_phase(tsweep) + 2*pi*fmax * (t - tsweep);
    ringdown_env = @(t) chirp_env(tsweep) * (1 - (t - tsweep) / (tseg*1e-3));

    % full piecewise waveform
    g_full = @(t) chirp_env(t) .* sin(chirp_phase(t)) .* (t >= 0) .* (t < tsweep) + ...
        ringdown_env(t) .* sin(ringdown_phase(t)) .* (t >= tsweep) .* (t < tsweep + tseg*1e-3);

end