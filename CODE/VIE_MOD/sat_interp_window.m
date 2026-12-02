% ************************************************************************
%   Description:
%   find the window of orbit epochs around the observation for satellite position interpolation
%
%   Reference:
%
%   Input:
%       scan_cur  - current scan
%       s_cur     - current satellite
%       n_points  - number of points
%  
%
%   Output:
%       t_interp_normalized  - interpolation points
%       t_obs_normalized     - observations points
%       refidx               - reference index
%
%   External calls:
%
%   Coded for VieVS:
%   10 Aug 2026 by H. Wolf 
%
%   Revision:
%   30 November 2026 H. Wolf: solve it with day, hour, minute and second
%                             fields instead of mjd in order to have higher precision
%
% ************************************************************************
function [t_interp_normalized, t_obs_normalized, refidx] = sat_interp_window(scan_cur, s_cur, n_points)
    if nargin < 3
        n_points = 14;
    end

    tim = scan_cur.tim(:)';
    obs_y = tim(1); obs_m = tim(2); obs_d = tim(3);
    obs_h = tim(4); obs_min = tim(5); obs_s = tim(6);
    % tim(7) = day of year; will not be used

    day0 = datenum(obs_y, obs_m, obs_d);

    %seconds since reference day
    t_obs = obs_h * 3600 + obs_min * 60 + obs_s;

    orb_day = datenum(s_cur.year(:), s_cur.month(:), s_cur.day(:)) - day0;  % full days
    t_orbit = orb_day * 86400 ...
              + s_cur.hour(:) * 3600 + s_cur.minu(:) * 60 + s_cur.sec(:);

    % next orbit epoch (in seconds)
    [~, idx_center] = min(abs(t_orbit - t_obs));

    % window around the observations Fenster
    n_before  = floor(n_points / 2);          % 7 when n=14
    start_idx = idx_center - n_before;
    end_idx   = start_idx + n_points - 1;

    if start_idx < 1 || end_idx > numel(t_orbit)
        error(['Satellite orbit data do not cover the required time!\n' ...
               'Observation %04d-%02d-%02d %02d:%02d:%06.3f, ' ...
               'orbit data from %04d-%02d-%02d %02d:%02d:%06.3f to %04d-%02d-%02d %02d:%02d:%06.3f.\n' ...
               'Add missing data to orbit data file!'], ...
               obs_y, obs_m, obs_d, obs_h, obs_min, obs_s, ...
               s_cur.year(1),   s_cur.month(1),   s_cur.day(1),   s_cur.hour(1),   s_cur.minu(1),   s_cur.sec(1), ...
               s_cur.year(end), s_cur.month(end), s_cur.day(end), s_cur.hour(end), s_cur.minu(end), s_cur.sec(end));
    end

    refidx = start_idx:end_idx;
    t_ref = t_orbit(refidx(1));
    t_interp_normalized = t_orbit(refidx) - t_ref;
    t_obs_normalized    = t_obs - t_ref;
end