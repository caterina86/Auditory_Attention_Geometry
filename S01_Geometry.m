
% Script to perform the PCA at subject-level.
% The input is represented by the activation matrices, after hyperalignment
% across subjects. 
% The code performs PCA, aligns the scores with the procrustes alignment and 
% extracts Principal angle and euclidian distances, from each ROI.
% It performs statistical analysis to test for regions in which PA or ED
% significantly changes due to attention, in the different soundscapes.

% August 2025 - cpedersini86@gmail.com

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

Exp_selected = 2; % 1 -> 3OW; 2 -> 3OA
shift = 0; 
nCond = 0; % 1 -> 3 PCs

if shift == 0
    iROI = 1:180;
    iROI_selected = [];
else
     iROI = [124 125 107 129 75 54 24 174 173 175 128 123 178 103 104 130 131 ...
         176 132 177 133 134 172 135 136 18 139 140 150 151 28 25 105 74 75 76];
    iROI_selected = [];
end

if shift == 1
    label_exp = 'aligned_NoScaling_EDObjects_shift';
else
    label_exp = 'aligned_NoScaling_EDObjects_NOshift';
end

if Exp_selected == 1 
    if nCond == 1
        StatDir = fullfile(path_results, 'figures/3OW/copes/mean', label_exp);
    else
        StatDir = fullfile(path_results, 'figures/3OW/copes/mean_VarianceExplained70', label_exp);
    end
else
    if nCond == 1
        StatDir = fullfile(path_results, 'figures/3OA/copes/mean', label_exp);
    else
        StatDir = fullfile(path_results, 'figures/3OA/copes/mean_VarianceExplained70', label_exp);
    end
end
mkdir(StatDir) 

nDim = 3; % Number of dimensions to keep in the pca
nExperiments = 5;  % Number of experiments (in total)
fontsize = 18;
nPermutations = 50000;  % Number of permutations for subject-level analysis

% Define category indices
nCategories = 3; % Humans, Instruments, Animals
categoryIdx = {
    1:6;   % Humans
    7:12;  % Instruments
    13:18  % Animals
    };
categoryNames = {'Hum', 'Ins', 'Ani'};



%% Load the aligned data, run the PCA, extract Principal Angle and Euclidia Distance and test for significant differences at ROI-level

for hemi_i = 1:length(hemi)

    for ROI_i = 1:length(iROI)
        
        resultsDir = fullfile(path_results, strtrim(list{iROI(ROI_i)}), hemi{hemi_i}, 'auditory_objects');

        load(fullfile(resultsDir, 'aligned_data.mat'));

        disp([strtrim(list{iROI(ROI_i)}) ' ' hemi{hemi_i}])

        for sub_i = 1:length(subjects)

            input = aligned;
    
            % Perform the PCA
            X_exp = cell(1, nExperiments);
            for expIdx = 1:nExperiments
                X_exp{expIdx} = input{expIdx,sub_i};
                X_exp{expIdx} = (X_exp{expIdx} - mean(X_exp{expIdx}, 1));
                [~, scores{expIdx},~,~,explained{sub_i}(:,expIdx)] = pca(X_exp{expIdx});
                
                % Compute cumulative explained variance
                cumExpl{sub_i}(:,expIdx) = cumsum(explained{sub_i}(:,expIdx));
            
                % Find number of components that explain at least 70% of the variance
                nComponents70{sub_i}(expIdx) = find(cumExpl{sub_i}(:,expIdx) >= 70, 1, 'first');
            end

            nPCs{ROI_i, sub_i} = max(nComponents70{sub_i}, [], 2);  
            
            if nCond == 1
                nCommon{sub_i} = nDim;
            else
                nCommon{sub_i} = max(nComponents70{sub_i}, [], 2);
                if nCommon{sub_i} == 1
                    nCommon{sub_i} = nCommon{sub_i}+1;
                end
            end

            % Align the scores across experiments
            for exp_i = 1:size(input,1)
                numeric_data = scores;
                reference_score = numeric_data{3};  % Choose experiment 3 as reference
                if exp_i == 3
                    aligned_tmp{exp_i} = reference_score;
                    procrustes_distances(sub_i, exp_i) = 0;  % Reference experiment distance is 0
                else
                    [d, aligned_matrix_score, transform] = procrustes(reference_score, numeric_data{exp_i}, 'Scaling', false);
                    aligned_tmp{exp_i} = aligned_matrix_score;
                    procrustes_distances(sub_i, exp_i) = d; % Store Procrustes distance
                end
            end

            Y_exp = aligned_tmp;
            data{sub_i, ROI_i} = Y_exp;
            scores_original{sub_i, ROI_i} = scores;

            % Select the experiments we want to analyze
            if Exp_selected == 1
                exp = [1,3,4];
            else
                exp = [2,3,5];
            end

            % Extract the centroid of each category
            for exp_ii = 1:length(exp)
                exp_i = exp(exp_ii);
                for catIdx = 1:nCategories
                    centroids_all{sub_i, exp_ii}(catIdx, :) = mean(Y_exp{exp_i}(categoryIdx{catIdx}, 1:nCommon{sub_i}), 1);
                end
            end

            % Euclidean Distance
            for exp_ii = 1:length(exp)
                exp_i = exp(exp_ii);
                for catIdx = 1:nCategories
                    idx = categoryIdx{catIdx};

                    if shift == 1
                        % align the centroids
                        ref_centroids = centroids_all{sub_i, 2}; % Experiment 3 is the reference
                        shift_vector = ref_centroids(catIdx, :) - centroids_all{sub_i, exp_ii}(catIdx, :);
                        Y_exp_aligned{exp_i} = Y_exp{exp_i}(idx, 1:nCommon{sub_i}) + shift_vector;
                        X2 = Y_exp{3}(categoryIdx{catIdx}, 1:nCommon{sub_i}); % Always Experiment 3
                        X1 = Y_exp_aligned{exp_i}(:, 1:nCommon{sub_i}); % Current experiment (2 attended or 2 distractors)
                    else
                        % Compute object-wise Euclidean distances between experiments
                        X2 = Y_exp{3}(categoryIdx{catIdx}, 1:nCommon{sub_i}); % Always Experiment 3
                        X1 = Y_exp{exp_i}(categoryIdx{catIdx}, 1:nCommon{sub_i}); % Current experiment (2 attended or 2 distractors)
                    end
                    % Compute Euclidean distance for each corresponding row
                    distances = sqrt(sum((X1 - X2).^2, 2));
                    % Compute the mean Euclidean distance
                    euclidean_distance{ROI_i,sub_i}(catIdx, exp_ii) = mean(distances);
                    EffectSize{ROI_i,sub_i}(catIdx, exp_ii) = mean(distances)/std(distances);
                    
                    mean_distance{sub_i}(catIdx, exp_ii) = mean(distances);
                    
                    if shift ==1
                        centroids_exp{exp_ii}(catIdx, :) = centroids_all{sub_i, exp_ii}(catIdx, :) + shift_vector;
                        stimuli = X1(:, 1:nCommon{sub_i});
                    else
                        centroids_exp{exp_ii}(catIdx, :) = centroids_all{sub_i, exp_ii}(catIdx, :);
                        stimuli = X1(:, 1:nCommon{sub_i});
                    end

                    for stimIdx = 1:size(stimuli, 1)
                        a = stimuli(stimIdx, :);
                        b = centroids_all{sub_i,exp_ii}(catIdx, :);
                        distances_within(stimIdx,1) = sqrt(sum((a - b).^2, 2));
                    end

                    distances_within_mean{sub_i}(catIdx, exp_ii) = mean(distances_within);
                    distances_within_allROIs{ROI_i, sub_i}(catIdx, exp_ii) = mean(distances_within);

                end

            end

            % Principal Angle
            for catIdx = 1:nCategories
                for expIdx = 1:nExperiments
                    [eigvecs{catIdx, expIdx, sub_i}, ~, ~, ~, explainedVariance{catIdx, expIdx, sub_i}] = ...
                        pca(Y_exp{expIdx}(categoryIdx{catIdx}, 1:nCommon{sub_i}));
                end
            end
            
            theta{sub_i} = zeros(nCategories, length(exp));  % pre-allocate            
            eigenvectors{ROI_i} = eigvecs;
            VarExp{ROI_i} = explainedVariance;

            for catIdx = 1:nCategories
                for exp_ii = 1:length(exp)
                    exp_i = exp(exp_ii);
                    V0 = eigvecs{catIdx, exp_i, sub_i}(:,1:2);
                    V1 = eigvecs{catIdx, 3, sub_i}(:,1:2);
                    cosTheta(catIdx, exp_ii) = planeAngle( ...
                        V0(:,1), V0(:,2), ...
                        V1(:,1), V1(:,2));
                    theta{sub_i}(catIdx, exp_ii) = acosd(cosTheta(catIdx, exp_ii));
                    theta_all{ROI_i,sub_i}(catIdx, exp_ii) = theta{sub_i}(catIdx, exp_ii);
                end
            end

            clear centroids_all centroids_exp;
        end

        save(fullfile(StatDir, ['ED' hemi{hemi_i} '.mat']), 'euclidean_distance')
        save(fullfile(StatDir, ['EffectSize' hemi{hemi_i} '.mat']), 'EffectSize')
        save(fullfile(StatDir, ['PA' hemi{hemi_i} '.mat']), 'theta_all')
        save(fullfile(StatDir, ['ScoresAligned' hemi{hemi_i} '.mat']), 'data')
        save(fullfile(StatDir, ['ScoresOriginal' hemi{hemi_i} '.mat']), 'scores_original')
        save(fullfile(StatDir, ['Eigenvectors' hemi{hemi_i} '.mat']), 'eigenvectors')
        save(fullfile(StatDir, ['EDWithin_' hemi{hemi_i} '.mat']), 'distances_within_allROIs')

        if any(iROI(ROI_i) == iROI_selected)

            for sub_i = 1:length(subjects)
                allCumExpl(:,:,sub_i) = cumExpl{sub_i};
            end
            % Compute mean and SEM
            meanCumExpl = mean(allCumExpl, 3);
            semCumExpl = std(allCumExpl, 0, 3) ./ sqrt(length(subjects));

            figureDir = fullfile(StatDir, strtrim(list{iROI(ROI_i)}));
            mkdir(figureDir)
            
            % Plot the cumulative variance explained
            figure;
            hold on;
            colors = lines(nExperiments);
            for expIdx = 1:nExperiments
                shadedErrorBar(1:17, meanCumExpl(:,expIdx), semCumExpl(:,expIdx), ...
                    'lineProps', {'Color', colors(expIdx,:), 'LineWidth', 1.5});
            end
            xlabel('Number of Principal Components', 'FontSize', 20);
            ylabel('Cumulative Variance Explained (%)', 'FontSize', 20); ylim([0 100]);
            xticks(1:1:17)
            legend({'3OW-Attended', '3OA-Atteded', 'OA', '3OW-Distractors', '3OA-Distractors'}, 'Location', 'best')
            title(['ROI ' strtrim(list{iROI(ROI_i)})], 'FontSize', 20);
            grid on;
            exportgraphics(gca, fullfile(figureDir, 'VarianceExplained.jpg'))

        end


        %% Test for significant difference with permutations
        pValues{ROI_i, hemi_i} = zeros(nCategories, 2);
        t_perm{ROI_i, hemi_i} = zeros(nCategories, 2);
        t_value{ROI_i, hemi_i} = zeros(nCategories, 2);

        for var_i = 1:2
            if var_i == 1
                x = theta; % Principal Angle
            else
                x = mean_distance; % ED using the pairwise distances
            end

            for catIdx = 1:nCategories
                for sub_i = 1:length(subjects)
                    exp1Att(sub_i,catIdx) = x{sub_i}(catIdx, 1);
                    exp2Att(sub_i,catIdx) = x{sub_i}(catIdx, 3);
                end
                [h, p{ROI_i, hemi_i}, ci, stats] = ttest(exp1Att(:,catIdx), exp2Att(:,catIdx));
                t_value{ROI_i, hemi_i}(catIdx, var_i) = stats.tstat;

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
                t_perm{ROI_i, hemi_i}(catIdx, var_i) = observed_diff / perm_std;

                % Compute p-value (two-tailed test)
                pValues{ROI_i, hemi_i}(catIdx, var_i) = mean(abs(perm_diffs) >= abs(observed_diff));
            end

        end
        
        Proc_Dist{ROI_i, hemi_i} = procrustes_distances;
        save(fullfile(StatDir, 'Proc_Dist.mat'), 'Proc_Dist') 

    end

end


%% Save the statistics
            
save(fullfile(StatDir, 'pValues.mat'), 'pValues') 
save(fullfile(StatDir, 't_perm.mat'), 't_perm') 
save(fullfile(StatDir, 't_value.mat'), 't_value') 

% Extract significant results after FDR-correction
repeatedCategories = repmat(categoryNames, 1, length(iROI))';
repeatedLabels = repelem(list(iROI), size(categoryNames,2));

load(fullfile(StatDir, 'pValues.mat'))
% Flatten all p-values into a single vector
p_all = cell2mat(pValues); % Convert cell array to numeric matrix
results = [repeatedLabels, repeatedCategories, num2cell(p_all)];
save(fullfile(StatDir, 'pValues_table.mat'), 'results') 

p_all = p_all(:); % Flatten into a column vector
% Perform FDR correction using mafdr
q_all = mafdr(p_all, 'BHFDR', true); 

% Reshape corrected p-values back to the original 3x2 structure in each cell
q_matrix = reshape(q_all, [], 4);
q_cells = num2cell(q_matrix);
results_fdr = [repeatedLabels, repeatedCategories, q_cells];
save(fullfile(StatDir, 'pValues_fdr.mat'), 'results_fdr') 



%% Plot the results on the brain surface

load(fullfile(StatDir, 't_perm.mat'))
t_perm = cell2mat(t_perm); % Convert cell array to numeric matrix
surfaces = [5 6];
alpha = 0.05;

% Loop over each category
for surf_i = 1:length(surfaces)
    surface = surfaces(surf_i);

    for categoryIdx = 1:length(categoryNames)
        category = categoryNames{categoryIdx};
        
        for ii = 2
            if ii == 1 % Principal Angle
                indx1 = 3;
                indx2 = 5;
            else % Euclidian Distance
                indx1 = 4;
                indx2 = 6;             
            end
    
            % Load p-values and t-values for the current category
            load(fullfile(StatDir, 'pValues_fdr.mat'))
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
            % Apply FDR correction to plot the results
            vals(vals_p>alpha) = nan;
        
            if max(vals) < 0
                min_val = -4.5; max_val = -2.5;
            else
                %min_val = 2.5; max_val = 4.5;
                min_val = min(vals); max_val = max(vals);
            end

            n = 256;
            cmap = hot(n);
            cmap = cmap(1:round(n*0.9), :);   % remove top 10% (white part)
            cmap = interp1(linspace(0,1,size(cmap,1)), cmap, linspace(0,1,n)); % resample smoothly
            cmap = max(min(cmap,1),0);        % ensure all values in [0,1]            
            
            if sum(~isnan(vals)) == 0
                [~,~, rgbimg] = cvnlookup('fsaverage',surface,vals,[-1 0],cmap,[],[],[],{'rgbnan',1, 'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames', 0});
            else
                %[~,~, rgbimg] = cvnlookup('fsaverage',surf,vals,[min(vals)-0.0001 max(vals)],flipud(jet),[],[],[],{'rgbnan',1, 'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames', 0});
                [~,~, rgbimg] = cvnlookup('fsaverage',surface,vals,[min_val max_val], cmap,[],[],[],{'rgbnan',1, 'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames', 0});
            end
            % Plot and save the image
            imshow(rgbimg);
            axis image off;
            axis off;
            
            % Setup color bar
            colormap(cmap)
            cb = colorbar('SouthOutside');
            set(gca,'FontSize',20)
            ylabel(cb,'t-values','Rotation',360);
            if sum(~isnan(vals)) == 0
                clim([-1 0]) % range of the colorbar    
            else
                clim([-4.5 -2.5])
            end
            
            if ii == 1
                if surface == 6
                    exportgraphics(gca, fullfile(StatDir, [category '_PA_tvalues.jpg']))
                else
                    exportgraphics(gca, fullfile(StatDir, [category '_PA_tvalues_medial.jpg']))
                end
            else
                if surface == 6
                    exportgraphics(gca, fullfile(StatDir, [category '_ED_tvalues.jpg']))
                else
                    exportgraphics(gca, fullfile(StatDir, [category '_ED_tvalues_medial.jpg']))
                end
            end        
        end
    end
end

close all;