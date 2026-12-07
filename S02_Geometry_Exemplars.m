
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

% Define the ROIs 
ROIsFolder = fullfile(baseDir, 'CSC/scripts/fsaverage/atlasmgz/');
roiLabel = readtable(fullfile(ROIsFolder, 'Glasser2016_ColorLUT.txt'));
roiIdx = get_roi('fsaverage', ROIsFolder); % two columnn vector, one for left hemi and one for right hemi
list = roiLabel.LabelName_(2:end);

% list of subjects
subjects = {'sc001' 'sc002' 'sc003' 'sc004' 'sc005' 'sc006' 'sc007' 'sc008' 'sc009' 'sc010' ...
    'sc011' 'sc012' 'sc013' 'sc014' 'sc015' 'sc016' 'sc017' 'sc018' 'sc019' 'sc020'};

object_names = {'hum_Art','hum_Eet','hum_Lot','hum_Mar','hum_Poi','hum_Tyt', ...
    'ins_Art', 'ins_eet','ins_Lot','ins_Mar','ins_Poi','ins_Tyt', ...
    'ani_Api','ani_Hus','ani_Hyl','ani_Kis','ani_Tip','ani_Val'};


iROI= [124 125 107 129 54 24 174 173 175 128 123 178 103 104 130 131 176 132 177 133 134 172 135 136 18 139 140 150 151 28 25 105 74 75 76];
%iROILabels = {'PBelt', 'A5', 'TA2', 'STSdp', '45', '6d', 'A1', 'LBelt', 'MBelt', 'A4', 'STSda', 'STGa', 'PI', '52', 'RI'}'; % labels of the selected ROIs

nExperiments = 5;  % Number of experiments (in total)
nPermutations = 50000;  % Number of permutations for subject-level analysis

% Define category indices
nCategories = 3; % Humans, Instruments, Animals

% Colors for the group-PCs
colors = [
    1 0 0;       % red
    0 0 1;       % blue
    0 1 0;       % green
];


% Select the experiment to extract and plot the t_values
Exp_selected = 2;
shift_i = 1;
hyperalignment = 1;
nCond = 0; % 1 -> 3 PCs, 0 -> variance explained = 70%

if shift_i == 1
    if hyperalignment == 1
        label_exp = 'aligned_NoScaling_EDObjects_Shift';
    else
        label_exp = 'EDObjects_Shift';
    end
else
    if hyperalignment == 1
        label_exp = 'aligned_NoScaling_EDObjects_NOshift';
    else
        label_exp = 'EDObjects_NOshift';
    end
end

if nCond == 1
    StatDir = fullfile(path_results, 'figures/examplers/copes/mean/Hyperalignment_scores_3PCs', label_exp);
else
    StatDir = fullfile(path_results, 'figures/examplers/copes/mean/Hyperalignment_scores_70VarExp', label_exp);
end
mkdir(StatDir) 


split_label = @(s) regexp(s, '(.*?)(\d+)$', 'tokens', 'once');



%% Load the aligned data, run the PCA, extract Principal Angle and Euclidian Distance and test for significant differences at ROI-level

for hemi_i = 1:length(hemi)

    for ROI_i = 1:length(iROI)

        resultsDir = fullfile(path_results, strtrim(list{iROI(ROI_i)}), hemi{hemi_i}, 'auditory_objects');
        mkdir(fullfile(StatDir, strtrim(list{iROI(ROI_i)})));

        if ~exist(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['ED_' hemi{hemi_i} '.mat']), 'file') || ~exist(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['scores_aligned_' hemi{hemi_i} '.mat']), 'file')
       
            disp('Loading the matrix')
            load(fullfile(resultsDir, 'data_examplers_reordered.mat'))
    
            % data dimensionality reduction
            for sub_i = 1:length(subjects)
    
                X_exp = cell(1, 1);
    
                X_exp{1} = cell2mat(matrix{1,sub_i}(1:36,2:end));
                X_exp{2} = cell2mat(matrix{2,sub_i}(1:36,2:end));
                X_exp{3} = cell2mat(matrix{3,sub_i}(:,2:end));
                % distractors 
                X_exp{4} = cell2mat(matrix{4,sub_i}(:,2:end));
                X_exp{5} = cell2mat(matrix{5,sub_i}(:,2:end));
                % visual
                X_exp{6} = cell2mat(matrix{1,sub_i}(37:end,2:end));
                X_exp{7} = cell2mat(matrix{2,sub_i}(37:end,2:end));
    
                for expIdx = 1:nExperiments+2
                    X_exp{expIdx} = (X_exp{expIdx} - mean(X_exp{expIdx}, 1));
                    [~, scores_sub{sub_i,expIdx},~,~,explained] = pca(X_exp{expIdx}, 'NumComponents', 35);
    
                    % Compute cumulative explained variance
                    cumExpl = cumsum(explained);
    
                    % Find number of components that explain at least 70% of the variance
                    nComponents70{sub_i}(expIdx) = find(cumExpl >= 70, 1, 'first');
                    clear explained cumExpl
                end
    
                nCommon{sub_i} = max(nComponents70{sub_i}, [], 2);
            end
             
            save(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['NumbPCs_' hemi{hemi_i} '.mat']), 'nCommon')
            save(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['scores_' hemi{hemi_i} '.mat']), 'scores_sub')

            if hyperalignment == 1
                transposed_data = cellfun(@(x) x', scores_sub(:,3), 'UniformOutput', false);
            
                % Step 3: Mean-center each row (i.e., subtract mean of each row across columns)
                mean_centered_data = cellfun(@(x) x - mean(x, 2), transposed_data, 'UniformOutput', false);
            
                % Step 4: Run hyperalignment (make sure your function accepts multiple inputs correctly)
                [aligned_exp, transforms] = hyperalign_noScaling(mean_centered_data{:});
            
                % Step 5: Transpose aligned data back to exemplars × PCs
                for subj_i = 1:length(subjects)
                    aligned_scores= aligned_exp{1,subj_i}';  % Save back into your structure                    scores_sub{ii,3} = aligned_scores{ii};
                    scores_sub{subj_i,3} = aligned_scores;
                end
            end
                
            % procrustes across experiments, within subject
            for sub_i = 1:length(subjects)

                % The procrustes can NOT be applied to a single vector, as
                % this is a single timepoint in N-space. Procrustes will always "align"
                % a single point to match the reference exactly — there's no room for
                % optimization across multiple points.

                % The procrustes can NOT be applied to a single matrix of
                % distractors, with 72 rows, as the row of the distractor in
                % the same trials take the same value.

                % scores auditory attention experiment 1
                scores{sub_i,1} = scores_sub{sub_i,1}(1:36,:);
                labels_scores{sub_i,1} = matrix{1, sub_i}(1:36,1);
                % scores auditory attention experiment 2
                scores{sub_i,2} = scores_sub{sub_i,2}(1:36,:);
                labels_scores{sub_i,2} = matrix{2, sub_i}(1:36,1);
                % scores experiment 3
                scores{sub_i,3} = scores_sub{sub_i,3};
                labels_scores{sub_i,3} = matrix{3, sub_i};

                % Select which distractors should be included in the first matrix:
                stimuli_exp1 = readtable(fullfile(baseDir, 'CSC/logs', subjects{sub_i}, [subjects{sub_i} '-exp1_run-1_stimuli_audio.txt']));

                for dist_i = 2:3
                    secondColName = stimuli_exp1.Properties.VariableNames{dist_i};
                    % Fix typo: replace 'Tytt' with 'Tyttö' if necessary
                    if startsWith(secondColName, 'Tytt')
                        secondColName = strrep(secondColName, 'Tytt_', 'Tyttö');
                    end
                    % Create a cell array including the column header and all values
                    labels_with_header = [{secondColName}; table2cell(stimuli_exp1(:, dist_i))];
                    % Get labels to match (excluding header)
                    match_labels = labels_with_header;
                    % Get the first column of scores
                    first_col = matrix{4, sub_i}(:,1);
                    % Initialize logical index
                    rows_to_keep = false(size(first_col));
                    % Loop through each label and check if it's contained in any row
                    for i = 1:length(match_labels)
                        wrapped_first_col = strcat('_', first_col, '_');  % cell array
                        target_label = ['_' match_labels{i} '_'];
                        rows_to_keep = rows_to_keep | contains(wrapped_first_col, target_label);
                    end
                    labels_scores{sub_i,dist_i+2} = matrix{4, sub_i}(rows_to_keep,1);
                    % Filter rows
                    scores{sub_i,dist_i+2} = scores_sub{sub_i,4}(rows_to_keep, :);
                end

                % Select which distractors should be included in the second matrix:
                stimuli_exp2 = readtable(fullfile(baseDir, 'CSC/logs', subjects{sub_i}, [subjects{sub_i} '-exp2_run-2_stimuli_audio.txt']));

                for dist_i = 2:3
                    secondColName = stimuli_exp2.Properties.VariableNames{dist_i};
                    % Fix typo: replace 'Tytt' with 'Tyttö' if necessary
                    if startsWith(secondColName, 'Tytt')
                        secondColName = strrep(secondColName, 'Tytt_', 'Tyttö');
                    end
                    % Create a cell array including the column header and all values
                    labels_with_header = [{secondColName}; table2cell(stimuli_exp2(:, dist_i))];
                    % Get labels to match (excluding header)
                    match_labels = labels_with_header;
                    % Get the first column of scores
                    first_col = matrix{5, sub_i}(:,1);
                    % Initialize logical index
                    rows_to_keep = false(size(first_col));
                    % Loop through each label and check if it's contained in any row
                    for i = 1:length(match_labels)
                        wrapped_first_col = strcat('_', first_col, '_');
                        target_label = ['_' match_labels{i} '_'];
                        rows_to_keep = rows_to_keep | contains(wrapped_first_col, target_label);
                    end
                    labels_scores{sub_i,dist_i+4} = matrix{5, sub_i}(rows_to_keep,1);
                    % Filter rows
                    scores{sub_i,dist_i+4} = scores_sub{sub_i,5}(rows_to_keep, :);
                end

                stimuli_exp1_visual = readtable(fullfile(baseDir, 'CSC/logs', subjects{sub_i}, [subjects{sub_i} '-exp1_run-1_stimuli.txt']));

                for vis_i = 1:3
                    secondColName = stimuli_exp1_visual.Properties.VariableNames{vis_i};
                    % Fix typo: replace 'Tytt' with 'Tyttö' if necessary
                    if startsWith(secondColName, 'Tytt')
                        secondColName = strrep(secondColName, 'Tytt_', 'Tyttö');
                    end
                    % Create a cell array including the column header and all values
                    labels_with_header = [{secondColName}; table2cell(stimuli_exp1_visual(:, vis_i))];
                    % Get labels to match (excluding header)
                    match_labels = labels_with_header;
                    % Get the first column of scores
                    input = matrix{1, sub_i}(37:end, 1);
                    first_col = input(:,1);
                    % Initialize logical index
                    rows_to_keep = false(size(first_col));
                    % Loop through each label and check if it's contained in any row
                    for i = 1:length(match_labels)
                        wrapped_first_col = strcat('_', first_col, '_');
                        target_label = ['_' match_labels{i} '_'];
                        rows_to_keep = rows_to_keep | contains(wrapped_first_col, target_label);
                    end
                    labels_scores{sub_i,vis_i+7} = input(rows_to_keep,1);
                    % Filter rows
                    scores{sub_i,vis_i+7} = scores_sub{sub_i,6}(rows_to_keep, :);
                end

                stimuli_exp2_visual = readtable(fullfile(baseDir, 'CSC/logs', subjects{sub_i}, [subjects{sub_i} '-exp2_run-2_stimuli.txt']));
                % Extract the name of the second column

                for vis_i = 1:3
                    secondColName = stimuli_exp2_visual.Properties.VariableNames{vis_i};
                    % Fix typo: replace 'Tytt' with 'Tyttö' if necessary
                    if startsWith(secondColName, 'Tytt')
                        secondColName = strrep(secondColName, 'Tytt_', 'Tyttö');
                    end
                    % Create a cell array including the column header and all values
                    labels_with_header = [{secondColName}; table2cell(stimuli_exp2_visual(:, vis_i))];
                    % Get labels to match (excluding header)
                    match_labels = labels_with_header;
                    % Get the first column of scores
                    input = matrix{2, sub_i}(37:end, 1);
                    first_col = input(:,1);
                    % Initialize logical index
                    rows_to_keep = false(size(first_col));
                    % Loop through each label and check if it's contained in any row
                    for i = 1:length(match_labels)
                        wrapped_first_col = strcat('_', first_col, '_');
                        target_label = ['_' match_labels{i} '_'];
                        rows_to_keep = rows_to_keep | contains(wrapped_first_col, target_label);
                    end
                    labels_scores{sub_i,vis_i+10} = input(rows_to_keep,1);
                    % Filter rows
                    scores{sub_i,vis_i+10} = scores_sub{sub_i,6}(rows_to_keep, :);
                end

                % Procrustes Alignment
                for exp_i = 1:size(scores,2)

                    reference_score = scores{sub_i, 3};

                    labels_A = labels_scores{sub_i,exp_i};
                    labels_B = matrix{3,sub_i}(:,1);

                    if exp_i == 3
                        scores_aligned{exp_i,sub_i} = [labels_B num2cell(reference_score)];  % Store aligned version
                    else

                        % for visual stimuli
                        if exp_i > 7 && exp_i <= 13

                            for ii = 1:size(labels_A,1)
                                if ~isempty(regexp(labels_A{ii}, 'P\d', 'once'))

                                    category = 'hum';
                                    labels_A{ii} = [labels_A{ii}(1:6), '_', category, labels_A{ii}(7:end)];
                                elseif contains(labels_A{ii}, 'I') || contains(labels_A{ii}, 'eetu')
                                    category = 'ins';
                                    labels_A{ii} = [labels_A{ii}(1:6), '_', category, labels_A{ii}(7:end)];
                                else
                                    category = 'ani';
                                    labels_A{ii} = [labels_A{ii}(1:6), '_', category, labels_A{ii}(7:end)];
                                end
                            end
                        end

                        get_exampler = @(label) regexp(label, '_([^_]+)$', 'tokens', 'once');
                        tokens_A = cellfun(get_exampler, labels_A, 'UniformOutput', false);
                        examplers_A = cellfun(@(x) x{1}, tokens_A, 'UniformOutput', false);
                        tokens_B = cellfun(get_exampler, labels_B, 'UniformOutput', false);
                        examplers_B = cellfun(@(x) x{1}, tokens_B, 'UniformOutput', false);

                        idxA = [];
                        idxB = [];

                        for i = 1:length(examplers_A)
                            tokenA = split_label(examplers_A{i});
                            prefixA = tokenA{1};
                            numA = str2double(tokenA{2});

                            for j = 1:length(examplers_B)
                                tokenB = split_label(examplers_B{j});
                                prefixB = tokenB{1};
                                numB = str2double(tokenB{2});

                                % Match if prefixes are equal and number is the same
                                if contains(prefixA, prefixB) && numA == numB
                                    idxA(end+1) = i;
                                    idxB(end+1) = j;
                                    break;
                                end
                            end
                        end

                        A_matched = scores{sub_i, exp_i}(idxA,:);
                        B_matched = scores{sub_i,3}(idxB,:);

                        [~, aligned_row, transform] = procrustes(B_matched, A_matched, 'Scaling', false);
                        scores_aligned{exp_i,sub_i} = [labels_A num2cell(aligned_row)];  % Store aligned version

                    end
                end
            end

            save(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['scores_aligned_' hemi{hemi_i} '.mat']), 'scores_aligned')

       
            for sub_i = 1:length(subjects)
    
                % Change the organization of the scores to have:
                % scores_distances{1,1} = attended experiment 1;
                % scores_distances{2,1} = attended experiment 2;
                % scores_distances{3,1} = visual experiment 1;
                % scores_distances{4,1} = visual experiment 2;
                % scores_distances{5,1} = distractors experiment 1;
                % scores_distances{6,1} = distractors experiment 2;
    
                scores_distances{1,sub_i} = scores_aligned{1, sub_i};
                scores_distances{3,sub_i} = [scores_aligned{8, sub_i}; scores_aligned{9, sub_i}; scores_aligned{10, sub_i}];
                scores_distances{2,sub_i} = scores_aligned{2, sub_i};
                scores_distances{4,sub_i} = [scores_aligned{11, sub_i}; scores_aligned{12, sub_i}; scores_aligned{13, sub_i}];
                scores_distances{5,sub_i} = [scores_aligned{4, sub_i}; scores_aligned{5, sub_i}];
                scores_distances{6,sub_i} = [scores_aligned{6, sub_i}; scores_aligned{7, sub_i}];

                labels_3 = scores_aligned{3, sub_i}(:,1);  % Labels from experiment 3

                for exp_i = 1:size(scores_distances, 1)

                    labels_1 = scores_distances{exp_i, sub_i}(:, 1);  % Labels from experiment 1 or 2
                    match_idx = zeros(size(labels_3));                % Preallocate with zeros

                    % --- Match labels ---
                    for ii = 1:length(labels_3)
                        core_label = labels_3{ii};  % e.g., 'ani_Api10'
                        token3 = regexp(core_label, '(\w*?)(\d+)$', 'tokens', 'once');
                        stem3 = token3{1}(10:end);  % e.g., 'Api'
                        num3  = token3{2};          % e.g., '10'

                        for jj = 1:length(labels_1)
                            stripped1 = regexprep(labels_1{jj}, '^(attended_|distractor_|aud_|vis_)', '');

                            if exp_i == 4
                                if contains(stripped1, 'P')
                                    category = 'hum';
                                elseif contains(stripped1, 'I') || contains(stripped1, 'eetu')
                                    category = 'ins';
                                else
                                    category = 'ani';
                                end
                                stripped1 = [stripped1(1:7), category, '_', stripped1(8:end)];
                            end

                            token1 = regexp(stripped1, '(\w*?)(\d+)$', 'tokens', 'once');
                            if isempty(token1), continue; end

                            stem1 = token1{1};
                            num1  = token1{2};

                            if strcmp(num1, num3) && contains(stem1, stem3)
                                match_idx(ii) = jj;
                            end
                        end
                    end

                    % --- Extract scores ---
                    X3 = cell2mat(scores_aligned{3, sub_i}(:, 2:end));     % Experiment 3 (labels_3 order)
                    X1 = cell2mat(scores_distances{exp_i, sub_i}(:, 2:end)); % Experiment 1 or 2

                    % Select number of PCs
                    if nCond == 1
                        X3 = X3(:, 1:3);
                        X1 = X1(:, 1:3);
                    else
                        X3 = X3(:, 1:nCommon{sub_i});
                        X1 = X1(:, 1:nCommon{sub_i});
                    end

                    % --- Rearrange X3 to match labels_1 order ---
                    nRows = length(labels_1);
                    nCols = size(X3, 2);
                    X3_matched = nan(nRows, nCols);
                    matched_flags = false(nRows, 1);

                    for ii = 1:length(match_idx)
                        jj = match_idx(ii);  % row index in labels_1
                        if jj > 0
                            X3_matched(jj, :) = X3(ii, :);  % place in correct order
                            matched_flags(jj) = true;
                        end
                    end

                    % Subset matched rows
                    X1_matched = X1(matched_flags, :);
                    X3_matched_final = X3_matched(matched_flags, :);
                    labels_matched = labels_1(matched_flags);

                    input = [];
                    input3 = [];
                    labels = [];

                    % --- Optional centroid shift alignment ---
                    if shift_i == 1
                        ref_centroids = zeros(3, size(X3_matched_final, 2));
                        category_keywords = {'ani', 'hum', 'ins'};

                        for catIdx = 1:3
                            keyword = category_keywords{catIdx};
                            matched_labels = labels_matched;

                            is_in_category = cellfun(@(x) contains(x, keyword), matched_labels);
                            local_idx = find(is_in_category);

                            ref_centroids(catIdx, :) = mean(X3_matched_final(local_idx, :), 1);
                            shift_vector = ref_centroids(catIdx, :) - mean(X1_matched(local_idx, :), 1);
                            aligned_rows = X1_matched(local_idx, :) + shift_vector;

                            input  = [input; aligned_rows];
                            input3 = [input3; X3_matched_final(local_idx, :)];
                            labels = [labels; matched_labels(local_idx)];
                        end
                    else
                        input  = X1_matched;
                        input3 = X3_matched_final;
                        labels = labels_matched;
                    end

                    % --- Recompute distances based on original order of labels_3 ---

                    for ii = 1:length(match_idx)
                        mi = match_idx(ii);  % Matching row in X1
    
                        if mi > 0
                            label_exemplar = labels_1{mi};
                            indx = find(strcmp(labels, label_exemplar), 1); 

                            if contains(label_exemplar, 'ani')
                                ref = ref_centroids(1, :) ;
                            elseif contains(label_exemplar, 'hum')
                                ref = ref_centroids(2, :) ;
                            else
                                ref = ref_centroids(3, :) ;
                            end
                              
                            dist = norm(input3(indx, :) - input(indx, :));  % Euclidean distance
                            distances{sub_i}(ii, exp_i) = dist;
                            dist_within = sqrt(sum((input(indx, :) - ref).^2, 2));
                            distances_within{sub_i}(ii, exp_i) = dist_within;
                            
                        else
                            distances{sub_i}(ii, exp_i) = nan;  % No match
                            distances_within{sub_i}(ii, exp_i) = nan;  % No match
                        end
                    end

                end

                % dimensions of T: rows = 144 (stimuli in experiment 3)
                T{sub_i} = table(labels_3, distances{sub_i}(:,1), distances{sub_i}(:,2), distances{sub_i}(:,3), distances{sub_i}(:,4), ...
                    distances{sub_i}(:,5), distances{sub_i}(:,6), 'VariableNames', {'Exampler', 'ED_AttExp1', ...
                    'ED_AttExp2', 'ED_VisExp1', 'ED_VisExp2', 'ED_DistExp1', 'ED_DistExp2'});  
    
                % Extract only the numeric distance columns; columns: ED
                distance_data =  T{sub_i}{:, 2:end};  % All columns except the first (label)
    
                % extract the mean oif distances for each object
                group_size = 48;
                [nRows, ~] = size(distance_data);
    
                % Preallocate output
                nGroups = floor(nRows / group_size);
    
                for i = 1:nGroups
                    row_range = (i-1)*group_size + (1:group_size);
                    mean_ED{sub_i}(i, :) = nanmean(distance_data(row_range, :), 1);
                end
    
                clear ref_centroids;
    
            end

            x = mean_ED;

            save(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['TableED_allStimuli_' hemi{hemi_i} '.mat']), 'T')
            save(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['ED_' hemi{hemi_i} '.mat']), 'x')

        else

            disp('Loading the scores')
            load(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['scores_aligned_' hemi{hemi_i} '.mat']));
    
            disp(['loading ED of region ' strtrim(list{iROI(ROI_i)})])
            load(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['ED_' hemi{hemi_i} '.mat']))
            load(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['TableED_allStimuli_' hemi{hemi_i} '.mat']), 'T')
        end



        %% Boxplot of mean values across participants
        if exist(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['BoxPlot_ED_' hemi{hemi_i} '.jpg']), 'file')
            disp('Figure already exists.');
        else
            figure; hold on; grid on;
    
            [nRows, nCols] = size(x{1});
            all_data = nan(nRows, nCols, length(subjects));
    
            for i = 1:length(subjects)
                all_data(:,:,i) = x{i};
            end
    
            for row = 1:nRows
                for col = 1:nCols
                    % Extract values across subjects
                    values = squeeze(all_data(row, col, :));
                    % Store as a column, and track the group
                    data_points(:, (row-1)*nCols + col) = values;
                    if row == 1
                        category = 'ani';
                    elseif row == 2
                        category = 'hum';
                    else
                        category = 'ins';
                    end
    
                    if col == 1
                        condition = 'ED_AttExp1';
                    elseif col == 2
                        condition = 'ED_AttExp2';
                    elseif col == 3
                        condition = 'ED_VisExp1';
                    elseif col == 4
                        condition = 'ED_VisExp2';
                    elseif col == 5
                        condition = 'ED_DistExp1';
                    elseif col == 6
                        condition = 'ED_DistExp2';
                    end
    
                    group_labels{(row-1)*nCols + col} = [category '_' condition];
                end
            end
    
            % Now reshape for boxplot
            data_vector = data_points(:);
            group_vector = repelem(group_labels, length(subjects))';
    
            % Plot
            boxplot(data_vector, group_vector);
            xline(6.5); xline(12.5)
            ylabel('Euclidean Distance', 'FontSize', 18);
            title('Boxplot of Mean Values Across Subjects', 'FontSize', 18);
            xtickangle(45);
            saveas(gca, fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['BoxPlot_ED_' hemi{hemi_i} '.jpg']));
            close all;
        end


        %% Test for significant difference with permutations
        pValues{ROI_i, hemi_i} = zeros(nCategories, 1);
        t_perm{ROI_i, hemi_i} = zeros(nCategories, 1);
    
        for catIdx = 1:nCategories
            if Exp_selected == 1 % auditory attended vs distractors - exp1
                att = 1;
                dist = 5;
                %dist = 2;
            elseif Exp_selected == 2 % auditory attended vs distractors - exp2
                att = 2;
                dist = 6;
            elseif Exp_selected == 3 % auditory attended vs visual - exp1
                att = 1;
                dist = 3;
            elseif Exp_selected == 4 % auditory attended vs visual - exp2
                att = 2;
                dist = 4;
            elseif Exp_selected == 5 % distractors vs visual - exp1
                att = 5;
                dist = 3;
            elseif Exp_selected == 6 % distractors vs visual - exp2
                att = 6;
                dist = 4;
            end
    
            for sub_i = 1:length(subjects)
                exp1Att(sub_i,catIdx) = x{sub_i}(catIdx, att);
                exp2Att(sub_i,catIdx) = x{sub_i}(catIdx, dist);
            end
    
            % Compute observed paired differences
            diffs = exp1Att(:,catIdx) - exp2Att(:,catIdx);
            observed_diff = mean(diffs);
            % Initialize a matrix to store permutation differences
            perm_diffs = zeros(nPermutations, 1);
            % Perform sign-flipping permutation test
            for permIdx = 1:nPermutations
                % Randomly flip signs (+1 or -1)
                flipSigns = randi([0,1], size(diffs)) * 2 - 1;
                permuted_diffs = diffs .* flipSigns;
                % Compute permuted difference mean
                perm_diffs(permIdx) = mean(permuted_diffs);
            end
            % Compute permutation-based standard deviation
            perm_std = std(perm_diffs);
    
            % Compute permutation t-value
            t_perm{ROI_i, hemi_i}(catIdx, 1) = observed_diff / perm_std;
    
            % Compute p-value (two-tailed test)
            pValues{ROI_i, hemi_i}(catIdx, 1) = mean(abs(perm_diffs) >= abs(observed_diff));
        end

    end

    close all;
end


% Concatenate all tables and add subject label
allData = table();  % Initialize empty table
for i = 1:length(subjects)
    Tsubjects = T{i};
    Tsubjects.Subject = repmat(string(sprintf('sc%03d', i)), height(T{i}), 1);  % Add subject column
    allData = [Tsubjects; allData];  % Concatenate
end

% Move Subject column to the first position (optional)
allData = movevars(allData, 'Subject', 'Before', 1);

% Save as Excel file
writetable(allData, fullfile(StatDir, 'AllSubjectsData.xlsx'));





%% Save the statistics, apply FDR correction and plot the results

if Exp_selected == 1 % auditory attended vs distractors - exp1
    experiment = 'Exp1_Att_Dist_revised';
elseif Exp_selected == 2 % auditory attended vs distractors - exp2
    experiment = 'Exp2_Att_Dist_revised';
elseif Exp_selected == 3 % auditory attended vs visual - exp1
    experiment = 'Exp1_Att_Visual_revised';
elseif Exp_selected == 4 % auditory attended vs visual - exp2
    experiment = 'Exp2_Att_Visual_revised';
elseif Exp_selected == 5 % distractors vs visual - exp1
    experiment = 'Exp1_Dist_Visual_revised';
elseif Exp_selected == 6 % distractors vs visual - exp2
    experiment = 'Exp2_Dist_Visual_revised';
end

mkdir(fullfile(StatDir, experiment));
save(fullfile(StatDir, experiment, 'pValues.mat'), 'pValues') 
save(fullfile(StatDir, experiment, 't_perm.mat'), 't_perm') 

% Extract significant results after FDR-correction
categoryNames = {'Ani', 'Hum', 'Ins'};
repeatedCategories = repmat(categoryNames, 1, length(iROI))';
repeatedLabels = repelem(list(iROI), size(categoryNames,2));

% Flatten all p-values into a single vector
p_all = cell2mat(pValues); % Convert cell array to numeric matrix
results = [repeatedLabels, repeatedCategories, num2cell(p_all)];
save(fullfile(StatDir, experiment, 'pValues_table.mat'), 'results') 

p_all = p_all(:); % Flatten into a column vector
% Perform FDR correction using mafdr
q_all = mafdr(p_all, 'BHFDR', true); 

% Reshape corrected p-values back to the original 3x2 structure in each cell
q_matrix = reshape(q_all, [], 2);
q_cells = num2cell(q_matrix);
results_fdr = [repeatedLabels, repeatedCategories, q_cells];
save(fullfile(StatDir, experiment, 'pValues_fdr.mat'), 'results_fdr') 




%% Plot the results on the brain surface

load(fullfile(StatDir, experiment, 't_perm.mat'))
t_perm = cell2mat(t_perm); % Convert cell array to numeric matrix
surfaces = [5 6];

% Loop over each category
for surf_i = 1:length(surfaces)
    surf = surfaces(surf_i);
    
    for categoryIdx = 1:length(categoryNames)
        category = categoryNames{categoryIdx};
        
        indx1 = 3;
        indx2 = 4;

        % Load p-values and t-values for the current category
        load(fullfile(StatDir, experiment, 'pValues_fdr.mat'))
        p_values = results_fdr(strcmp(results_fdr(:,2), category), :);
        p_values_lh = cell2mat(p_values(:,indx1)); % Extract FDR-corrected p-values
        p_values_rh = cell2mat(p_values(:,indx2)); % Extract FDR-corrected p-values
        p_values_all = [p_values_lh, p_values_rh];
    
        repeatedCategories = repmat(categoryNames, 1, length(iROI))';
        repeatedLabels = repelem(list(iROI), size(categoryNames,2));
        results = [repeatedLabels, repeatedCategories, num2cell(t_perm)];
        t_values = results(strcmp(results(:,2), category), :);
        t_values_lh = cell2mat(t_values(:,indx1)); % Extract FDR-corrected p-values
        t_values_rh = cell2mat(t_values(:,indx2)); % Extract FDR-corrected p-values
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
        vals(vals_p>0.05) = nan;
    
        if sum(~isnan(vals)) == 0
            [~,~, rgbimg] = cvnlookup('fsaverage',surf,vals,[-1 0],flipud(jet),[],[],[],{'rgbnan',1, 'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames', 0});
        else
            [~,~, rgbimg] = cvnlookup('fsaverage',surf,vals,[min(vals)-0.0001 max(vals)],flipud(jet),[],[],[],{'rgbnan',1, 'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames', 0});
        end
        % Plot and save the image
        imshow(rgbimg);
        axis image off;
        axis off;
        
        % Setup color bar
        colormap(flipud(jet))
        cb = colorbar('SouthOutside');
        set(gca,'FontSize',20)
        ylabel(cb,'t-values','Rotation',360);
        if sum(~isnan(vals)) == 0
            clim([-1 0]) % range of the colorbar    
        else
            clim([min(vals)-0.0001 max(vals)])
        end
    
        if surf == 6
            exportgraphics(gca, fullfile(StatDir, experiment, [category '_ED_tvalues.jpg']))
            exportgraphics(gca, fullfile(StatDir, experiment, [category '_ED_tvalues.pdf']))
        else
            exportgraphics(gca, fullfile(StatDir, experiment, [category '_ED_tvalues_medial.jpg']))
            exportgraphics(gca, fullfile(StatDir, experiment, [category '_ED_tvalues_medial.pdf']))
        end
    end
end

close all;

