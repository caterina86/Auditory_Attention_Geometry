clearvars; close all;

baseDir = uigetdir(pwd, 'Select the base directory');
githubDir = uigetdir(pwd, 'Select the GitHub directory');

% dependencies for the visualization on a lateral surface
addpath(genpath(fullfile(githubDir, 'cvncode'))); % https://github.com/cvnlab/cvncode
addpath(genpath(fullfile(githubDir, 'knkutils'))); % https://github.com/cvnlab/knkutils
addpath(genpath(fullfile(githubDir, 'gifti'))); % https://github.com/gllmflndn/gifti

addpath(genpath(fullfile(baseDir, 'CSC/scripts/toolbox')));
addpath(genpath(getenv('FREESURFER_HOME'))); % Ensure FREESURFER_HOME is set
setenv('SUBJECTS_DIR', fullfile(baseDir, 'CSC/scripts'));

ROIsFolder = fullfile(baseDir, 'CSC/scripts/fsaverage/atlasmgz/');
roiLabel = readtable(fullfile(ROIsFolder, 'Glasser2016_ColorLUT.txt'));
roiIdx = get_roi('fsaverage', ROIsFolder); % two columnn vector, one for left hemi and one for right hemi
list = roiLabel.LabelName_(2:end);

% Define the experiment and conditions
Experiment = 1;
condition = '3PCs'; % '70VarExp'; '3PCs'
label = 'ED_noShift'; % 'ED_Shift_Category'; 'ED_noShift'; 'Diff'; 'Diff_Shift'

resultsDir = fullfile(baseDir, 'CSC/results_balanced/figures/examplers/copes/mean', ['Hyperalignment_scores_' condition], 'ED_Behavioural/Regression_Correct');
stats = readtable(fullfile(resultsDir, ['Exp' num2str(Experiment) '_' condition '_' label], ['behavioral_stats_Exp' num2str(Experiment) '_bothHemi_' condition '_' label '.xlsx']));

% extract left and right hemisphere
stats_lh = stats(strcmp(stats.hemisphere, 'lh'), :);
t_lh = stats_lh.t_value;
p_lh = stats_lh.p_one;
ROIs_lh = stats_lh.ROI;

% Extract right hemisphere rows
stats_rh = stats(strcmp(stats.hemisphere, 'rh'), :);
t_rh = stats_rh.t_value;
p_rh = stats_rh.p_one;
ROIs_rh = stats_rh.ROI;

alpha = 0.01;

% Find index in list for each ROI in stats_rh.ROI
[tf, pos] = ismember(stats_rh.ROI, list);
iROI = pos;   % positions of each ROI in list


%% Plot the results on the brain surface

surf = 6;

% Load p-values and t-values for the current category
p_values_lh = p_lh; % Extract FDR-corrected p-values
p_values_rh = p_rh; % Extract FDR-corrected p-values
p_values_all = [p_values_lh, p_values_rh];

t_values_lh = t_lh; % Extract FDR-corrected p-values
t_values_rh = t_rh; % Extract FDR-corrected p-values
t_values_all = [t_values_lh, t_values_rh];

hSize = get_surfsize('fsaverage');
hSizeIdx = [1, hSize(1); hSize(1)+1, sum(hSize)]; % Hemisphere indexing

% Initialize p-value maps with NaN (or zeros) to store values for all ROIs
p_map_lh = NaN(size(roiIdx, 1), 1);  % Left hemisphere
p_map_rh = NaN(size(roiIdx, 1), 1);  % Right hemisphere
t_map_lh = NaN(size(roiIdx, 1), 1);  % Left hemisphere
t_map_rh = NaN(size(roiIdx, 1), 1);  % Right hemisphere

for ROI_i = 1:length(iROI)
    % Get the indices of vertices belonging to each ROI in the Glasser Atlas
    indx_lh = (roiIdx(:,1) == iROI(ROI_i));
    indx_rh = (roiIdx(:,2) == iROI(ROI_i));

    % Assign the p-value to all vertices in the ROI (keeping previous values)
    p_map_lh(indx_lh) = p_values_all(ROI_i,1);
    p_map_rh(indx_rh) = p_values_all(ROI_i,2);
    t_map_lh(indx_lh) = t_values_all(ROI_i,1);
    t_map_rh(indx_rh) = t_values_all(ROI_i,2);
end

% Plot the results on the lateral surface of the brain
vals = [t_map_lh; t_map_rh];
vals_p = [p_map_lh; p_map_rh];

% Identify significant and non-significant vertices
roi_mask  = ~isnan(vals);          % vertices inside any ROI
sig_mask  = vals_p < alpha;        % significant vertices
gray_mask = roi_mask & ~sig_mask;  % ROI vertices but non-significant
            
vals_plot = NaN(size(vals));
vals_plot(sig_mask) = vals(sig_mask);

% Assign gray value to non-significant ROI vertices
if any(sig_mask)
    gray_val = -10 - 0.5;
else
    gray_val = 0;
end
vals_plot(gray_mask) = gray_val;

% Define color map and limits
n = 256; 
% 1️⃣ Create truncated hot (remove white top)
cmapHot = hot(n);
cmapHot = cmapHot(1:round(n*0.9), :);                          % remove white
cmapHot = interp1(linspace(0,1,size(cmapHot,1)), cmapHot, linspace(0,1,n)); % resample
cmapHot = max(min(cmapHot,1),0);                                % ensure [0,1]

% 2️⃣ Prepend gray for "zero" / NaNs
grayColor = [0.8 0.8 0.8]; 
cmap = [grayColor; (cmapHot)];  % flip so stronger color = more negative            

val_limits = [-5.5 -2.5];

[~,~, rgbimg] = cvnlookup('fsaverage', 6, vals_plot, val_limits, cmap, [], [], [], ...
    {'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames',0});

imshow(rgbimg);
axis image off; axis off;
colormap(cmapHot);
cb = colorbar('SouthOutside');
ylabel(cb,'t-values','Rotation',360);
if sum(~isnan(vals)) == 0
    clim([-1 0]) 
else
    clim(val_limits);
end

exportgraphics(gca, fullfile(resultsDir, ['Exp' num2str(Experiment) '_' condition '_' label '.jpg']))

close all;