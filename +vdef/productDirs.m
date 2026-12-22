function P = productDirs(build)
%PRODUCTDIRS Where one build's products live, for every driver and figure.
%   P = PRODUCTDIRS() returns the directories of the build the figure set
%   is drawn from: the SURFACE-COUPLED rebuild ('nozc'), made without
%   multipass's z-motion compensation (opr_vvel/server/run_multipass_nozc.sh
%   and run_vvel_nozc.sh). The radar rides on the ice, so the compensation
%   shifted every pass by the tide; the rebuild is the one to use.
%   P = PRODUCTDIRS('zmotion') returns the original compensated build, kept
%   only for comparisons against it.
%
%   WHY THIS EXISTS. Each driver and figure used to carry its own absolute
%   paths to the products, so switching builds meant editing a dozen
%   scripts and a figure set could silently mix two builds. Every script
%   now asks here, and RADAR_VELOCITY_BUILD ('nozc' or 'zmotion') switches
%   them all at once without touching a script.
%
%   P.build         'nozc' or 'zmotion'
%   P.root          the vvel scratch tree the networks live in
%   P.mp_dir        multipass products (<line>_multipass03.mat)
%   P.net_dir       all-pairs vvel network, 500 m blocks
%   P.net_fine_dir  all-pairs vvel network, 125 m blocks
%   P.vvel_suffix   net_dir's name after 'CSARP_vvel' (strain_rates.m,
%                   tidal_deformation.m take the products by suffix)
%
%   See also vdef.figureDir.

if nargin < 1 || isempty(build)
  build = getenv('RADAR_VELOCITY_BUILD');
  if isempty(build), build = 'nozc'; end
end
root = '/kucresis/scratch/hoffmana_sta/vvel/2022_Antarctica_Ground';
switch build
  case 'nozc'
    mp_dir = fullfile(root, 'CSARP_multipass_nozc'); sfx = '_nozc';
  case 'zmotion'
    mp_dir = '/cresis/dataproducts/opr_data/accum/2022_Antarctica_Ground/CSARP_multipass'; sfx = '';
  otherwise
    error('vdef:productDirs:build', 'unknown build ''%s'' (nozc or zmotion)', build);
end
P = struct('build', build, 'root', root, 'mp_dir', mp_dir, ...
  'net_dir', fullfile(root, ['CSARP_vvel_net' sfx]), ...
  'net_fine_dir', fullfile(root, ['CSARP_vvel_net_fine' sfx]), ...
  'vvel_suffix', ['_net' sfx]);
end
