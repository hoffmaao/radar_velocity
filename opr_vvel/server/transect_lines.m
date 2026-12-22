function L = transect_lines(name)
%TRANSECT_LINES The camp-to-McMurdo repeat transect, as combine_passes inputs.
%   L = TRANSECT_LINES() returns every section of the transect as a struct
%   array; L = TRANSECT_LINES(name) returns the one section called name and
%   errors on an unknown name. Used by run_combine_passes_scratch.m (to
%   build each section's input) and run_multipass_scratch.m (to build its
%   product).
%
%   THE DATA. The traverse between the EastWind camp at Windless Bight
%   (-77.694, 168.09, where every 2022 segment starts and ends) and McMurdo
%   (-77.83, 166.9) was radar-profiled on four trips, two seasons apart in
%   date but on the same flagged route:
%     Feb 2024 out   2023_Antarctica_Ground  20240202_01 + 20240202_02
%     Feb 2024 back  2023_Antarctica_Ground  20240203_03 + _04 + _05
%     Dec 2024 out   2024_Antarctica_Ground2 20241218_02 frames 2-3
%     Dec 2024 back  2024_Antarctica_Ground2 20241218_02 frames 9-10
%   The two Feb trips are a day apart, the two Dec trips ~2 h apart, and
%   Feb to Dec is ~320 days - the interannual pairs are the ones that see
%   firn densification and viscous strain; the same-season pairs are the
%   null test. There is NO 2022 transect: the Dec 2022 survey stays within
%   ~5 km of the camp (it is the Windless Bight grounding-zone line), and
%   the Nov 2023 segments near McMurdo (20231124_01, 20231130_01) head SE
%   toward the airfields, off this route. The 2025-26 season is ~185 km
%   away at lon 158.7.
%
%   WHY SECTIONS. combine_passes keeps a pass only if its trajectory
%   comes within dist_min of BOTH endpoints. The Feb trips were recorded
%   in several segments, so over the whole transect no Feb segment
%   qualifies except 20240202_02 on the camp half and 20240202_01 on the
%   McMurdo half - which is why the Oct 2025 flowline_EAGER1/EAGER2
%   products hold 3 of their 7 listed inputs and have no Feb return trip
%   at all. Cutting the transect at the three points where a Feb segment
%   ends and the next begins (each pair of segments shares its end/start
%   point to the metre) makes every trip one contiguous segment on every
%   section, so all four trips enter every product:
%     S1 camp -> J2   Feb out 20240202_02, Feb back 20240203_03   ~12 km
%     S2 J2   -> J1   Feb out 20240202_02, Feb back 20240203_04   ~1.7 km
%     S3 J1   -> J3   Feb out 20240202_01, Feb back 20240203_04   ~11 km
%     S4 J3   -> McM  Feb out 20240202_01, Feb back 20240203_05   ~8.5 km
%   J2 = 20240203_03/_04 junction, J1 = 20240202_01/_02, J3 = 20240203_04/_05.
%   The camp endpoint is ~0.2 km down the route from where the Feb
%   segments start and stop (the flowline_EAGER1 start), the McMurdo one
%   ~0.1 km inside the shortest Feb segment (the flowline_EAGER2 stop).
%
%   Each L(k) has: name, start/stop (struct lat, lon), dist_min [m],
%   master_pass_idx (the main pass, by OUTPUT pass index - each input
%   yields exactly one pass, which run_combine_passes_scratch.m checks),
%   trip (labels in pass order), and passes (combine_passes input struct:
%   day_seg, frms, param_fn, in_path, imgs, param_override). imgs {[1 1]}
%   is wf 1 / adc 1 in both seasons: the same 600-900 MHz band, transmit
%   antenna and receive path; only the pulse length differs (0.5 us Feb,
%   0.1 us Dec), which pulse compression absorbs.
%
%   See also run_combine_passes_scratch, run_multipass_scratch.

f23 = 'accum_param_2023_Antarctica_Ground.xlsx';
f24 = 'accum_param_2024_Antarctica_Ground2.xlsx';
camp = struct('lat', -77.69500, 'lon', 168.07500);
J2   = struct('lat', -77.76888, 'lon', 167.71493);
J1   = struct('lat', -77.78718, 'lon', 167.64466);
J3   = struct('lat', -77.81952, 'lon', 167.25929);
mcm  = struct('lat', -77.83200, 'lon', 166.90600);

trip = {'2024-02 out', '2024-02 back', '2024-12 out', '2024-12 back'};
dec  = {mk('20241218_02', [2 3], f24), mk('20241218_02', [9 10], f24)};

L = [ ...
  section('EW_MCM_S1', camp, J2, {mk('20240202_02', 1, f23), mk('20240203_03', 1, f23), dec{:}}, trip) ...
  section('EW_MCM_S2', J2,   J1, {mk('20240202_02', 1, f23), mk('20240203_04', 1, f23), dec{:}}, trip) ...
  section('EW_MCM_S3', J1,   J3, {mk('20240202_01', 1, f23), mk('20240203_04', 1, f23), dec{:}}, trip) ...
  section('EW_MCM_S4', J3,  mcm, {mk('20240202_01', 1, f23), mk('20240203_05', 1, f23), dec{:}}, trip)];

if nargin >= 1 && ~isempty(name)
  k = find(strcmp({L.name}, char(name)));
  if isempty(k)
    error('transect_lines:name', 'unknown transect section ''%s'' (have %s)', ...
      char(name), strjoin({L.name}, ', '));
  end
  L = L(k);
end
end

function s = section(nm, a, b, p, trip)
s = struct('name', nm, 'start', a, 'stop', b, 'dist_min', 100, ...
  'master_pass_idx', 1, 'trip', {trip}, 'passes', [p{:}]);
end

function p = mk(day_seg, frms, param_fn)
p = struct('day_seg', day_seg, 'frms', frms, 'param_fn', param_fn, ...
  'in_path', '', 'imgs', {{[1 1]}}, 'param_override', []);
end
