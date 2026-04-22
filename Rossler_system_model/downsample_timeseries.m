function [x_ds, fs_new, idx] = downsample_timeseries(x, fs, fs_new)
% DOWNSAMPLE_TIMESERIES
%   Downsample a continuous-time sampled signal by integer factor
%   for information-theoretic analysis.
%
% Inputs:
%   x       : [N x D] data matrix (N time points, D variables)
%             (assumed to be AFTER burn-in removal)
%   fs      : original sampling rate (Hz), e.g. fs = 1/dt
%   fs_new  : target sampling rate (Hz), must satisfy fs_new <= fs
%
% Outputs:
%   x_ds    : downsampled data
%   fs_new  : actual sampling rate after downsampling
%   idx     : indices used for downsampling (for reproducibility)
%
% Notes:
%   - This function performs simple decimation (no filtering),
%     assuming original sampling rate is sufficiently high.
%   - Designed for MI / TE robustness testing, not signal reconstruction.

    arguments
        x (:,:) double
        fs (1,1) double {mustBePositive}
        fs_new (1,1) double {mustBePositive}
    end

    if fs_new > fs
        error('Target sampling rate fs_new must be <= original fs.');
    end

    % Downsampling factor
    factor = fs / fs_new;

    % Enforce integer factor
    factor_int = round(factor);
    if abs(factor - factor_int) > 1e-6
        warning(['fs/fs_new is not integer (%.3f). ', ...
                 'Using nearest integer factor = %d.'], factor, factor_int);
    end

    % Effective new sampling rate
    fs_new = fs / factor_int;

    % Downsample indices
    idx = 1:factor_int:size(x,1);

    % Downsample
    x_ds = x(idx, :);

end

