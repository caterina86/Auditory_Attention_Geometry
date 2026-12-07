

% Script to perform the PCA at subject-level, align the scoes with the procrustes alignment and 
% extract Principal angle and euclidian distances, fro each ROI;
% Perform statistical analysis to test for regions in which PA or ED
% significantly changes according to the soundscape.

clearvars; close all;

baseDir = uigetdir(pwd, 'Select the base directory');
path_results = fullfile(baseDir, 'CSC/results_balanced');
addpath(genpath(fullfile(baseDir, 'CSC/scripts/toolbox')));
addpath(genpath(getenv('FREESURFER_HOME'))); % Ensure FREESURFER_HOME is set
setenv('SUBJECTS_DIR', fullfile(baseDir, 'CSC/scripts'));

githubDir = uigetdir(pwd, 'Select the GitHub directory');
addpath(genpath(fullfile(githubDir, 'cvncode'))); % https://github.com/cvnlab/cvncode
addpath(genpath(fullfile(githubDir, 'knkutils'))); % https://github.com/cvnlab/knkutils
addpath(genpath(fullfile(githubDir, 'gifti'))); % https://github.com/gllmflndn/gifti

hemi = {'lh' 'rh'};

% Define the ROIs => copy the gifti function
ROIsFolder = fullfile(baseDir, 'CSC/scripts/fsaverage/atlasmgz/');

roiLabel = readtable(fullfile(ROIsFolder, 'Glasser2016_ColorLUT.txt'));
roiIdx = get_roi('fsaverage', ROIsFolder); % two columnn vector, one for left hemi and one for right hemi
list = roiLabel.LabelName_(2:end);

object_names = {'hum_Art','hum_Eet','hum_Lot','hum_Mar','hum_Poi','hum_Tyt', ...
    'ins_Art', 'ins_eet','ins_Lot','ins_Mar','ins_Poi','ins_Tyt', ...
    'ani_Api','ani_Hus','ani_Hyl','ani_Kis','ani_Tip','ani_Val'};


iROI= [124 125 107 129 75 54 24 174 173 175 128 123 178 103 104 130 131 176 132 177 133 134 172 135 136 18 139 140 150 151 28 25 105 74 75 76];
%iROILabels = {'PBelt', 'A5', 'TA2', 'STSdp', '45', '6d', 'A1', 'LBelt', 'MBelt', 'A4', 'STSda', 'STGa', 'PI', '52', 'RI'}'; % labels of the selected ROIs


% Define category indices
nCategories = 3; % Humans, Instruments, Animals
categoryIdx = {
    1:6;   % Humans
    7:12;  % Instruments
    13:18  % Animals
    };

% in experimen2, skip subject 03, run 1 for shorter amount of data collected.
Exp_selected = 1;

subjects = {'sc001' 'sc002' 'sc003' 'sc004' 'sc005' 'sc006' 'sc007' 'sc008' 'sc009' 'sc010' ...
    'sc011' 'sc012' 'sc013' 'sc014' 'sc015' 'sc016' 'sc017' 'sc018' 'sc019' 'sc020'};

nCond = 1; % 1 -> 3 PCs, 0 -> variance explained = 70%

label_exp = 'aligned_NoScaling_EDObjects_Runs';

if nCond == 1
    StatDir = fullfile(path_results, 'figures/examplers/copes/mean/Hyperalignment_scores_3PCs', label_exp);
else
    StatDir = fullfile(path_results, 'figures/examplers/copes/mean/Hyperalignment_scores_70VarExp', label_exp);
end
mkdir(StatDir) 

resultsPath = fullfile(path_results, 'figures/examplers/copes/mean/Scores_Runs');
nRuns = 4;
allResults = [];



%% Load the aligned data, run the PCA, extract Principal Angle and Euclidia Distance and test for significant differences at ROI-level

for ROI_i = 1:length(iROI)

    for hemi_i = 1:2

        resultsDir = fullfile(resultsPath, strtrim(list{iROI(ROI_i)}));
        % Load the scores aligned
        load(fullfile(resultsDir, ['scores_aligned_' hemi{hemi_i} '_Runs.mat']))
        load(fullfile(resultsDir, ['NumbPCs_' hemi{hemi_i} '.mat']), 'nCommon')           

        for sub_i = 1:length(subjects)

            disp(sub_i)

            for run_i = 1:nRuns
                
                if Exp_selected == 2 && sub_i == 3 && run_i == 1
                    continue; % skips this iteration of the loop
                end
                
                % Load the stimuli order
                stimuli_exp1 = readlines(fullfile(baseDir, 'CSC/logs', subjects{sub_i}, [subjects{sub_i} '-exp1_run-' num2str(run_i) '_stimuli_audio.txt']));
                stimuli_exp2 = readlines(fullfile(baseDir, 'CSC/logs', subjects{sub_i}, [subjects{sub_i} '-exp2_run-' num2str(run_i) '_stimuli_audio.txt']));
           
                if Exp_selected == 1
                    input = stimuli_exp1;
                    indx_exp = 1;
                else
                    input = stimuli_exp2;
                    indx_exp = 2;
                end
                    
                scores{1,sub_i} = scores_aligned{sub_i, 1,run_i};
                scores{2,sub_i} = scores_aligned{sub_i, 2,run_i};
                
                if Exp_selected == 1
                    distractors = [scores_aligned{sub_i, indx_exp+3, run_i}; scores_aligned{sub_i, indx_exp+4, run_i}];
                else
                    distractors = [scores_aligned{sub_i, indx_exp+4, run_i}; scores_aligned{sub_i, indx_exp+5, run_i}];
                end

                for i = 1:size(input, 1)-1
                    % Split the string into individual labels
                    labels = strsplit(input{i}, ',');
    
                    for j = 1:length(labels)
                        if contains(labels{j}, 'I') || contains(labels{j}, 'eetu')
                            category = 'ins';
                        elseif contains(labels{j}, 'P')
                            category = 'hum';
                        else
                            category = 'ani';
                        end
    
                        % Use regexp to extract the digits at the end of the string
                        number_part = regexp(labels{j}, '\d+$', 'match', 'once');
                        list_labels_exp3 = scores_aligned{sub_i, 3,run_i}(:,1);  % cell array of labels
    
                        % the first stimulus is the attended one:
                        if j == 1
                            pattern = ['^attended_' category '_' strtrim(labels{j}(1:3)) number_part '$'];
                            list_labels = scores_aligned{sub_i, indx_exp,run_i}(:,1);  % cell array of labels
                            pattern_exp3 = ['^attended_' category '_' strtrim(labels{j}(1:3)) number_part '$'];
    
                            match_idx(i,j) = find(~cellfun('isempty', regexp(list_labels, pattern)));
                            match_idx_exp3(i,j) = find(~cellfun('isempty', regexp(list_labels_exp3, pattern_exp3)));
                        else
                            list_labels = distractors(:,1);  % cell array of labels
                            label = ['distractor_aud_' category '_' strtrim(labels{j}(1:3)) number_part];
    
                            % Extract name part and digit from your short label
                            tokens = regexp(label, ['^distractor_aud_' category '_(\w+?)(\d+)$'], 'tokens');
                            name_core = tokens{1}{1};   % 'Mar'
                            digit = tokens{1}{2};       % '3'
    
                            if strcmp(category, 'ani')
                                % Animals don't have 'I' before the digit
                                pattern = ['^distractor_aud_' category '_.*' name_core '.*\D' digit '$'];
                                pattern_exp3 = ['^attended_' category '_.*' name_core digit '$'];
                            elseif strcmp(category, 'ins') && ~strcmp(name_core, 'eet')
                                pattern = ['^distractor_aud_' category '_.*' name_core '.*I' digit '$'];
                                pattern_exp3 = ['^attended_' category '_.*' name_core digit '$'];
                            elseif strcmp(category, 'ins') && strcmp(name_core, 'eet')
                                pattern = ['^distractor_aud_' category '_.*' name_core '.*\D' digit '$'];
                                pattern_exp3 = ['^attended_' category '_.*' name_core digit '$'];
                            else
                                pattern = ['^distractor_aud_' category '_.*' name_core '.*P' digit '$'];
                                pattern_exp3 = ['^attended_' category '_.*' name_core digit '$'];
                            end
    
                            % Find the index using regexp
                            match_idx(i,j) = find(~cellfun('isempty', regexp(list_labels, pattern)));
                            match_idx_exp3(i,j) = find(~cellfun('isempty', regexp(list_labels_exp3, pattern_exp3)));
    
                        end
    
                    end
                end
    
                split_label = @(s) regexp(s, '(.*?)(\d+)$', 'tokens', 'once');
  
                % Initialize category-specific storage
                all_humans = [];
                all_instruments = [];
                all_animals = [];
                
                for ii_tmp = 1:size(input,1)-1
                    labels_tmp = strsplit(input{ii_tmp}, ',');
                
                    for i = 1:3
                        label_str = labels_tmp{i};
                        if nCond == 1
                            pc_tmp = scores_aligned{sub_i, 3, run_i}(match_idx_exp3(ii_tmp,i), 2:4);  % 1x3 vector
                        else
                            pc_tmp = scores_aligned{sub_i, 3, run_i}(match_idx_exp3(ii_tmp,i), 2:nCommon{sub_i}+1);  % 1x3 vector
                        end

                        % ---- Determine category and concatenate ----
                        if contains(label_str, 'P')
                            all_humans = [all_humans; pc_tmp];
                        elseif contains(label_str, 'I')
                            all_instruments = [all_instruments; pc_tmp];
                        else
                            all_animals = [all_animals; pc_tmp];
                        end
                    end
                end
                
                category_centroids = struct();
                category_centroids.human = mean(cell2mat(all_humans), 1);
                category_centroids.instrument = mean(cell2mat(all_instruments), 1);
                category_centroids.animal = mean(cell2mat(all_animals), 1);

                for ii = 1:size(input,1)-1
                
                    labels = strsplit(input{ii}, ',');
                    label_all{ii,1} = labels{1};
                    label_all{ii,2} = labels{2};
                    label_all{ii,3} = labels{3};
                
                    for i = 1:3
                        % ---- Get original PC for exp1 (attended and distractors) ----
                        if nCond == 1
                            if i == 1
                                pc_raw(i,:) = [scores_aligned{sub_i, indx_exp, run_i}{match_idx(ii,i), 2:4}];
                            else
                                pc_raw(i,:) = [distractors{match_idx(ii,i), 2:4}];
                            end
                        else
                            if i == 1
                                pc_raw(i,:) = [scores_aligned{sub_i, indx_exp, run_i}{match_idx(ii,i), 2:nCommon{sub_i}+1}];
                            else
                                pc_raw(i,:) = [distractors{match_idx(ii,i), 2:nCommon{sub_i}+1}];
                            end
                        end
                
                        % ---- Determine category and subtract centroid ----
                        label_str = labels{i};
                        if contains(label_str, 'P')
                            category = 'human';
                        elseif contains(label_str, 'I')
                            category = 'instrument';
                        else
                            category = 'animal';
                        end
                
                        centroid = category_centroids.(category);
                        pc(i,:) = pc_raw(i,:) - centroid;  % centered PC from exp1
                    end
                
                    % ---- Get PC coords from experiment 3 (not centered) ----
                    for i = 1:3
                        if nCond == 1
                            pc_exp3(i,:) = scores_aligned{sub_i, 3, run_i}(match_idx_exp3(ii,i), 2:4);
                        else
                            pc_exp3(i,:) = scores_aligned{sub_i, 3, run_i}(match_idx_exp3(ii,i), 2:nCommon{sub_i}+1);
                        end
                    end

                    % Compute shift vector and apply alignment
                    centroid_exp3 = mean(cell2mat(pc_exp3), 1);  % 1x3 vector (mean across the 3 categories)
                    shift_vector = centroid_exp3 - mean(pc_raw, 1);  % Per-row shift
                    aligned_pc = pc_raw + shift_vector;   % Apply shift
                    
                    % Compute EDs (shifted) based on the soundscape -> NOT
                    % considered in the analysis
                    % ED_shifted_attended{sub_i, ii, run_i} = norm(cell2mat(pc_exp3(1,:)) - aligned_pc(1, :));
                    % ED_shifted_dist1{sub_i, ii, run_i}    = norm(cell2mat(pc_exp3(2,:)) - aligned_pc(2, :));
                    % ED_shifted_dist2{sub_i, ii, run_i}    = norm(cell2mat(pc_exp3(3,:)) - aligned_pc(3, :));
                    % 
                    % ---- Compute distances (centered exp1 → raw exp3)
                    % ---- the order of the elements is irrelevant
                    ED_centered_attended{sub_i, ii, run_i} = norm(cell2mat(pc_exp3(1,:)) - pc(1,:));
                    ED_centered_dist1{sub_i, ii, run_i}    = norm(cell2mat(pc_exp3(2,:)) - pc(2,:));
                    ED_centered_dist2{sub_i, ii, run_i}    = norm(cell2mat(pc_exp3(3,:)) - pc(3,:));
                
                    % ---- Compute uncentered distances (optional) ----
                    ED_raw_attended{sub_i, ii, run_i} = norm(cell2mat(pc_exp3(1,:)) - pc_raw(1,:));
                    ED_raw_dist1{sub_i, ii, run_i}    = norm(cell2mat(pc_exp3(2,:)) - pc_raw(2,:));
                    ED_raw_dist2{sub_i, ii, run_i}    = norm(cell2mat(pc_exp3(3,:)) - pc_raw(3,:));
                                                
                    % % ---- Compute EDs between each exemplar and the centroid of the category ---- 
                    % ED_attended_centroid{sub_i, ii, run_i} = norm(cell2mat(pc_exp3(1,:)) - centroid_exp3);
                    % ED_dist1_centroid{sub_i, ii, run_i}    = norm(cell2mat(pc_exp3(2,:)) - centroid_exp3);
                    % ED_dist2_centroid{sub_i, ii, run_i}    = norm(cell2mat(pc_exp3(3,:)) - centroid_exp3);

                end
            end

            clear match_idx match_idx_exp3;

            % Visual
            for run_i = 1:nRuns

                if Exp_selected == 2 && sub_i == 3 && run_i == 1
                    continue; % skips this iteration of the loop
                end

                % Load the stimuli order
                stimuli_exp1 = readlines(fullfile(baseDir, 'CSC/logs', subjects{sub_i}, [subjects{sub_i} '-exp1_run-' num2str(run_i) '_stimuli.txt']));
                stimuli_exp2 = readlines(fullfile(baseDir, 'CSC/logs', subjects{sub_i}, [subjects{sub_i} '-exp2_run-' num2str(run_i) '_stimuli.txt']));
           
                if Exp_selected == 1
                    input = stimuli_exp1;
                    indx_exp = 1;
                else
                    input = stimuli_exp2;
                    indx_exp = 2;
                end
                    
                scores{1,sub_i} = [scores_aligned{sub_i, 8, run_i}; scores_aligned{sub_i, 9, run_i}; scores_aligned{sub_i, 10, run_i}];
                scores{2,sub_i} = [scores_aligned{sub_i, 11, run_i}; scores_aligned{sub_i, 12, run_i}; scores_aligned{sub_i, 13, run_i}];
                nTrials = size(input, 1)-1;

                match_idx = NaN(nTrials, 3);
                match_idx_exp3 = NaN(nTrials, 3);

                for i = 1:nTrials
                    % Split the string into individual labels
                    labels = strsplit(input{i}, ',');
    
                    for j = 1:length(labels)
                        if contains(labels{j}, 'I') || contains(labels{j}, 'eetu')
                            category = 'ins';
                        elseif contains(labels{j}, 'P')
                            category = 'hum';
                        else
                            category = 'ani';
                        end
    
                        % Use regexp to extract the digits at the end of the string
                        number_part = regexp(labels{j}, '\d+$', 'match', 'once');
                        list_labels_exp3 = scores_aligned{sub_i, 3,run_i}(:,1);  % cell array of labels
    
                        % the first stimulus is the attended one:
                        list_labels = scores{indx_exp,sub_i}(:,1); 
                        label = ['visual_' category '_' strtrim(labels{j}(1:3)) number_part];
                        
                        % Extract name part and digit from your short label
                        tokens = regexp(label, ['^visual_' category '_(\w+?)(\d+)$'], 'tokens');
                        name_core = tokens{1}{1};   % 'Mar'
                        digit = tokens{1}{2};       % '3'
                        
                        if strcmp(category, 'ani')
                            % Animals don't have 'I' before the digit
                            pattern = ['^visual_' category '_.*' name_core '.*\D' digit '$'];
                            pattern_exp3 = ['^attended_' category '_.*' name_core digit '$'];
                        elseif strcmp(category, 'ins') && ~strcmp(name_core, 'eet')
                            pattern = ['^visual_' category '_.*' name_core '.*I' digit '$'];
                            pattern_exp3 = ['^attended_' category '_.*' name_core digit '$'];
                        elseif strcmp(category, 'ins') && strcmp(name_core, 'eet')
                            pattern = ['^visual_' category '_.*' name_core '.*\D' digit '$'];
                            pattern_exp3 = ['^attended_' category '_.*' name_core digit '$'];
                        else
                            pattern = ['^visual_' category '_.*' name_core '.*P' digit '$'];
                            pattern_exp3 = ['^attended_' category '_.*' name_core digit '$'];
                        end
                        
                        % Find the index using regexp
                        match_idx(i,j) = find(~cellfun('isempty', regexp(list_labels, pattern)));
                        match_idx_exp3(i,j) = find(~cellfun('isempty', regexp(list_labels_exp3, pattern_exp3)));
    
                    end
                end
    
                split_label = @(s) regexp(s, '(.*?)(\d+)$', 'tokens', 'once');
             
                % Initialize category-specific storage
                all_humans = [];
                all_instruments = [];
                all_animals = [];
                
                for ii_tmp = 1:size(input,1)-1
                    labels_tmp = strsplit(input{ii_tmp}, ',');
                
                    for i = 1:3
                        label_str = labels_tmp{i};
                        if nCond == 1
                            pc_tmp = scores_aligned{sub_i, 3, run_i}(match_idx_exp3(ii_tmp,i), 2:4);  % 1x3 vector
                        else
                            pc_tmp = scores_aligned{sub_i, 3, run_i}(match_idx_exp3(ii_tmp,i), 2:nCommon{sub_i}+1);  % 1x3 vector
                        end

                        % ---- Determine category and concatenate ----
                        if contains(label_str, 'P')
                            all_humans = [all_humans; pc_tmp];
                        elseif contains(label_str, 'I')
                            all_instruments = [all_instruments; pc_tmp];
                        else
                            all_animals = [all_animals; pc_tmp];
                        end
                    end
                end
                
                category_centroids = struct();
                category_centroids.human = mean(cell2mat(all_humans), 1);
                category_centroids.instrument = mean(cell2mat(all_instruments), 1);
                category_centroids.animal = mean(cell2mat(all_animals), 1);

                for ii = 1:size(input,1)-1
                
                    labels = strsplit(input{ii}, ',');
                    label_all{ii,1} = labels{1};
                    label_all{ii,2} = labels{2};
                    label_all{ii,3} = labels{3};
                
                    for i = 1:3
                        % ---- Get original PC for exp1 (attended and distractors) ----
                        if nCond == 1
                            pc(i,:) = [scores{indx_exp,sub_i}{match_idx(ii,i),2:4}];
                        else
                            pc(i,:) = [scores{indx_exp,sub_i}{match_idx(ii,i),2:nCommon{sub_i}+1}];
                        end
                
                        % ---- Determine category and subtract centroid ----
                        label_str = labels{i};
                        if contains(label_str, 'P')
                            category = 'human';
                        elseif contains(label_str, 'I')
                            category = 'instrument';
                        else
                            category = 'animal';
                        end
                
                        centroid = category_centroids.(category);
                        pc(i,:) = pc_raw(i,:) - centroid;  % centered PC from exp1
                    end
                
                    % ---- Get PC coords from experiment 3 (not centered) ----
                    for i = 1:3
                        if nCond == 1
                            pc_exp3(i,:) = scores_aligned{sub_i, 3, run_i}(match_idx_exp3(ii,i), 2:4);
                        else
                            pc_exp3(i,:) = scores_aligned{sub_i, 3, run_i}(match_idx_exp3(ii,i), 2:nCommon{sub_i}+1);
                        end
                    end

                    % Compute shift vector and apply alignment
                    centroid_exp3 = mean(cell2mat(pc_exp3), 1);  % 1x3 vector (mean across the 3 categories)
                    shift_vector = centroid_exp3 - mean(pc_raw, 1);  % Per-row shift
                    aligned_pc = pc_raw + shift_vector;   % Apply shift
                    
                    % Compute EDs (shifted)  based on the soundscape
                    ED_shifted_attended{sub_i, ii+36, run_i} = norm(cell2mat(pc_exp3(1,:)) - aligned_pc(1, :));
                    ED_shifted_dist1{sub_i, ii+36, run_i}    = norm(cell2mat(pc_exp3(2,:)) - aligned_pc(2, :));
                    ED_shifted_dist2{sub_i, ii+36, run_i}    = norm(cell2mat(pc_exp3(3,:)) - aligned_pc(3, :));
                
                    % ---- Compute distances (centered exp1 → raw exp3) ----
                    ED_centered_attended{sub_i, ii+36, run_i} = norm(cell2mat(pc_exp3(1,:)) - pc(1,:));
                    ED_centered_dist1{sub_i, ii+36, run_i}    = norm(cell2mat(pc_exp3(2,:)) - pc(2,:));
                    ED_centered_dist2{sub_i, ii+36, run_i}    = norm(cell2mat(pc_exp3(3,:)) - pc(3,:));
                
                    % ---- Compute uncentered distances (optional) ----
                    ED_raw_attended{sub_i, ii+36, run_i} = norm(cell2mat(pc_exp3(1,:)) - pc_raw(1,:));
                    ED_raw_dist1{sub_i, ii+36, run_i}    = norm(cell2mat(pc_exp3(2,:)) - pc_raw(2,:));
                    ED_raw_dist2{sub_i, ii+36, run_i}    = norm(cell2mat(pc_exp3(3,:)) - pc_raw(3,:));
                                                
                    % Compute EDs between each exemplar and the centroid of the category
                    ED_attended_centroid{sub_i, ii+36, run_i} = norm(cell2mat(pc_exp3(1,:)) - centroid_exp3);
                    ED_dist1_centroid{sub_i, ii+36, run_i}    = norm(cell2mat(pc_exp3(2,:)) - centroid_exp3);
                    ED_dist2_centroid{sub_i, ii+36, run_i}    = norm(cell2mat(pc_exp3(3,:)) - centroid_exp3);

                end
            end

            clear pc_raw pc pc_exp3 match_idx match_idx_exp3;
        end
        

        %% Create the table for each ROI
        
        % Get the sizes of the cell arrays
        [num_subs, num_ii, num_runs] = size(ED_raw_attended);
        

        % --- Main Script Without Function, Skipping Subject 3's Problematic Run ---
        
        result = [];
        result_diff = [];
        result_centered = [];
        result_centered_diff = [];
        result_shifted = [];
        result_centroid = [];
        
        for sub_i = 1:num_subs
            for run_i = 1:num_runs
                
                % Skip run_i of subject 3 if it's the problematic run
                if Exp_selected == 2 && sub_i == 3 && run_i == 1
                    continue; % skips this iteration of the loop
                end

                % Determine valid trials
                if sub_i == 3
                    valid_ii = find(~cellfun(@isempty, squeeze(ED_raw_attended(sub_i, :, run_i))));
                else
                    valid_ii = 1:48;
                end
        
                for ii = valid_ii
                    % Raw
                    result = [result; ...
                        ED_raw_attended{sub_i, ii, run_i}; ...
                        ED_raw_dist1{sub_i, ii, run_i}; ...
                        ED_raw_dist2{sub_i, ii, run_i}];
                    
                    % Compute the mean of dist1 and dist2
                    mean_dist = mean([ED_raw_dist1{sub_i, ii, run_i}, ED_raw_dist2{sub_i, ii, run_i}]);
                    % Compute the difference
                    diff = ED_raw_attended{sub_i, ii, run_i} - mean_dist;
                    result_diff = [result_diff; ...
                        diff; ...
                        0; ...
                        0];

                    % Shifted
                    result_shifted = [result_shifted; ...
                        ED_shifted_attended{sub_i, ii, run_i}; ...
                        ED_shifted_dist1{sub_i, ii, run_i}; ...
                        ED_shifted_dist2{sub_i, ii, run_i}];
        
                    % Centered
                    result_centered = [result_centered; ...
                        ED_centered_attended{sub_i, ii, run_i}; ...
                        ED_centered_dist1{sub_i, ii, run_i}; ...
                        ED_centered_dist2{sub_i, ii, run_i}];

                    % Compute the mean of dist1 and dist2
                    mean_dist_centered = mean([ED_centered_dist1{sub_i, ii, run_i}, ED_centered_dist2{sub_i, ii, run_i}]);
                    % Compute the difference
                    diff_centered = ED_centered_attended{sub_i, ii, run_i} - mean_dist_centered;
                    result_centered_diff = [result_centered_diff; ...
                        diff_centered; ...
                        0; ...
                        0];  

                    % Centroid
                    result_centroid = [result_centroid; ...
                        ED_attended_centroid{sub_i, ii, run_i}; ...
                        ED_dist1_centroid{sub_i, ii, run_i}; ...
                        ED_dist2_centroid{sub_i, ii, run_i}];

                end
            end
        end
        
        % --- Labels Extraction ---
        all_labels = {};
        
        for sub_i = 1:length(subjects)
            for run_i = 1:4
                % Skip problematic run for subject 3
                if Exp_selected == 2 && sub_i == 3 && run_i == 1
                    continue; % skips this iteration of the loop
                end
                modality = ["_stimuli_audio.txt", "_stimuli.txt"];
                
                for modality_i = 1:2 
                    file_path = fullfile(baseDir, 'CSC/logs', subjects{sub_i}, ...
                        [subjects{sub_i} '-exp' num2str(Exp_selected) '_run-' num2str(run_i) modality{modality_i}]);
        
                    if isfile(file_path)
                        stimuli_exp = readlines(file_path);
                        stimuli_exp = stimuli_exp(stimuli_exp ~= "");
        
                        for i = 1:numel(stimuli_exp)
                            split_labels = strsplit(strtrim(stimuli_exp{i}), ',');
                            all_labels = [all_labels, split_labels];
                        end
                    else
                        warning('File not found: %s', file_path);
                    end
                end
            end
        end
        
        all_labels = all_labels(:);
        n_trials = size(all_labels, 1);
        n_labels = 1;
        all_categories = strings(n_trials, n_labels);
        
        for ii = 1:n_trials
            for jj = 1:n_labels
                label = all_labels{ii, jj};
                if startsWith(label, 'eetu', 'IgnoreCase', true)
                    all_categories(ii, jj) = "instrument";
                elseif ~isempty(regexp(label, 'P\d+$', 'once'))
                    all_categories(ii, jj) = "speech";
                elseif ~isempty(regexp(label, 'I\d+$', 'once'))
                    all_categories(ii, jj) = "instrument";
                else
                    all_categories(ii, jj) = "animal";
                end
            end
        end
        
        label_value = strtrim(list{iROI(ROI_i)});
        roi_label_column = repmat({label_value}, size(result, 1), 1);
        experiment_num = repmat(2,size(result, 1), 1);
        
        % Recompute run labels safely
        total_trials = size(result, 1) / 3;
        runs_sequence = [];
        
        for sub_i = 1:length(subjects)
            for run_i = 1:4
                if Exp_selected == 2 && sub_i == 3 && run_i == 1
                    continue; % skips this iteration of the loop
                end
                runs_sequence = [runs_sequence; repmat(run_i, 48*3, 1)];
            end
        end
        
        allTables = [];
        
        for sub_i = 1:length(subjects)
            subject = subjects{sub_i};
            for run_i = 1:4

                if Exp_selected == 2 && sub_i == 3 && run_i == 1
                    continue; % skips this iteration of the loop
                end

                logFile = fullfile(baseDir, 'CSC', 'logs', subject, ...
                    sprintf('%s_exp%d_run%d_log.txt', subject, Exp_selected, run_i));
        
                if isfile(logFile)
                    T = readtable(logFile, 'FileType', 'text');
        
                    if iscell(T.task)
                        T.task = string(T.task);
                    end
        
                    T_sorted = sortrows(T, 'task');
                    T_repeated = repelem(T_sorted, 3, 1);
                    T_repeated.Subject = repmat(string(subject), height(T_repeated), 1);
                    T_repeated.Run = repmat(run_i, height(T_repeated), 1);
                    allTables = [allTables; T_repeated];
                else
                    warning('File not found: %s', logFile);
                end
            end
        end
        
        condition = {'att'; 'dist1'; 'dist2'};
        N = size(result, 1);
        cond_label_column = condition(mod((0:N-1)', numel(condition)) + 1);
        label_hemi = strtrim(hemi{hemi_i});
        hemi_label_column = repmat({label_hemi}, size(result, 1), 1);
        
        results{hemi_i} = table(roi_label_column, allTables.Subject, hemi_label_column, runs_sequence, experiment_num, allTables.trial, ...
            allTables.task, cond_label_column, all_labels, all_categories, result, result_shifted, result_centered, result_centroid, result_diff, result_centered_diff, allTables.extra, allTables.behav, ...
            'VariableNames', {'ROI', 'subject', 'hemisphere', 'Run', 'Experiment', 'Trial', 'Task', 'Condition', 'Exemplar', 'Object', ...
            'ED_noShift', 'ED_Shift_Soundscape', 'ED_Shift_Category', 'ED_Centroid', 'Diff', 'Diff_Shift', 'Extra', 'Behavioral'});

    end

    % merge the two hemispheres in 1 table
    results_ROI = [results{1,1}; results{1,2}];

    % if nCond == 1
    %     writetable(results_ROI, fullfile(StatDir, ['ED_results_' strtrim(list{iROI(ROI_i)}) '_Exp' num2str(Exp_selected) '_Hyper_3PCs_Complete.xlsx']), 'Sheet', 'AllData');
    % else
    %     writetable(results_ROI, fullfile(StatDir, ['ED_results_' strtrim(list{iROI(ROI_i)}) '_Exp' num2str(Exp_selected) '_Hyper_70VarExp_Complete.xlsx']), 'Sheet', 'AllData');
    % end

    % concatenate across ROIs
    allResults = [allResults; results_ROI];  

end


% save the final table with all ROIs and hemispheres
if nCond == 1
    writetable(allResults, fullfile(StatDir, ['ED_results_AllROIs_Exp' num2str(Exp_selected) '_Hyper_3PCs_Complete.xlsx']), 'Sheet', 'AllData');
else
    writetable(allResults, fullfile(StatDir, ['ED_results_AllROIs_Exp' num2str(Exp_selected) '_Hyper_70VarExp_Complete.xlsx']), 'Sheet', 'AllData');
end

















