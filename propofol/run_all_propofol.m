% RUN_ALL  runs every task in order.
% each task loads what the one before it saved, so the order matters.
%
% every task begins with clc, which wipes the command window, so a full run
% would otherwise leave only the last task's output on screen. diary writes
% everything to out/run_all_log.txt as it goes, and that file survives.

clc; clear all; close all;

projDir = fileparts(mfilename('fullpath'));
if isempty(projDir), projDir = pwd; end
if ~exist(fullfile(projDir,'out'),'dir'), mkdir(fullfile(projDir,'out')); end
logFile = fullfile(projDir,'out','run_all_log.txt');
if isfile(logFile), delete(logFile); end
diary(logFile);
diary on

% the tasks are called one line at a time on purpose. a loop over a list of
% names does not work here, because the clear all at the top of each task
% wipes the list out of the workspace before the next turn of the loop.
task01_data
task02_filters
task03_features
task04_classify
task05_index
task06_plant
task07_tuning
task08_loop
task09_argument

diary off
% no variable is used here on purpose: the clear all inside the last task has
% already wiped this script's own workspace, logFile included.
disp('all tasks finished.')
disp('everything printed is saved in out/run_all_log.txt')
disp('run task10_gui to look at the results.')
