clear;
clc;

analysis_mode_override = 'wo_iso';
run(fullfile(fileparts(mfilename('fullpath')), 'run_fiber_photometry_pipeline.m'));
