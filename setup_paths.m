% setup_paths.m - Add all project subdirectories to the MATLAB path.
%
%   Run this script before executing any experiment scripts.
%   It adds the solvers/, utils/, and experiments/ directories
%   so that all functions are accessible from any working directory.

project_root = fileparts(mfilename('fullpath'));
addpath(fullfile(project_root, 'solvers'));
addpath(fullfile(project_root, 'utils'));
addpath(fullfile(project_root, 'experiments'));

fprintf('Project paths added successfully.\n');
