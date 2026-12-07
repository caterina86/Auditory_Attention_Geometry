
% Surrogate data to test the results.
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

% Define the ROIs => copy the gifti function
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

iROI= 1:180; 

Exp_selected = 2; % 1 -> 3OW; 2 -> 3OA
shift = 0;

if Exp_selected == 1
    exp = [1,3,4];
else
    exp = [2,3,5];
end

if shift == 1
    label_exp = 'aligned_NoScaling_EDObjects_shift';
else
    label_exp = 'aligned_NoScaling_EDObjects_NOshift';
end

if Exp_selected == 1 
    StatDir_surrogate = fullfile(path_results, 'figures/3OW/copes/mean_surrogate', label_exp);
    StatDir = fullfile(path_results, 'figures/3OW/copes/mean', label_exp);
else
    StatDir_surrogate = fullfile(path_results, 'figures/3OA/copes/mean_surrogate', label_exp);
    StatDir = fullfile(path_results, 'figures/3OA/copes/mean', label_exp);
end
mkdir(StatDir) 

nDim = 3; % Number of dimensions to keep in the pca
nExperiments = 5;  % Number of experiments (in total)
fontsize = 18;

% Define category indices
nCategories = 3; % Humans, Instruments, Animals
categoryIdx = {
    1:6;   % Humans
    7:12;  % Instruments
    13:18  % Animals
    };
categoryNames = {'Hum', 'Ins', 'Ani'};

surrogateMode = 'row'; %'rowcol';'full'
alpha = 0.05;



%% -------------------- Permutations settings --------------------
% For quick test run:
testMode = 0;

if testMode == 1
    nPerms = 5; % small number for testing
    subjects_test = subjects(1:20); 
    iROI_test = iROI(1:2);
else
    nPerms = 1000;            
    subjects_test = subjects;
    iROI_test = iROI;
end


outputName = 'Null_distributions_Rows_AcrossMatrices';

mkdir(fullfile(StatDir, outputName, 'ED'));
mkdir(fullfile(StatDir, outputName, 'PA'));

count = 0;


%% -------------------- Loop over hemispheres and ROIs --------------------
for ROI_i = 1:length(iROI_test)
    
    disp(count);

    for hemi_i = 1:length(hemi)
        
        % Load aligned data for this ROI
        resultsDir = fullfile(path_results, strtrim(list{iROI_test(ROI_i)}), hemi{hemi_i}, 'auditory_objects');
        load(fullfile(resultsDir, 'aligned_data.mat')) % variable: aligned
        
        disp(['Processing ROI: ' strtrim(list{iROI_test(ROI_i)}) ' - Hemi: ' hemi{hemi_i}])
        
        if ~exist(fullfile(StatDir, outputName, 'ED', ['ED_' strtrim(list{iROI_test(ROI_i)}) '_' hemi{hemi_i} '_exp' num2str(Exp_selected) '_' surrogateMode '.mat']), 'file')

            for sub_i = 1:length(subjects_test)
                
                mean_distance = cell(nPerms,1);
                theta_all = cell(nPerms,1);
                
                for perm = 1:nPerms
                    
                    [nRows, nCols] = size(aligned{1,1});
                    
                    % -------------------- Shuffle rows independently --------------------
                    X_exp = cell(length(exp),1);
                    scores = cell(length(exp),1);
                    shuffled_matrix = cell(length(exp),1);

                    for catIdx = 1:nCategories
                        
                        % Step 1: extract category rows from each experiment
                        cat_data = cell(length(exp),1);
                        for expIdx = 1:length(exp)
                            cat_data{expIdx} = aligned{exp(expIdx), sub_i}(categoryIdx{catIdx}, :);
                        end
                        
                        % Step 2: concatenate across experiments
                        concatenated = vertcat(cat_data{:});   % [nRowsTotal x nCols]
                        
                        % Step 3: shuffle rows
                        shuffled_concat = concatenated(randperm(size(concatenated,1)), :);
                        
                        % Step 4: split back into experiments
                        nRowsPerExp = size(cat_data{1},1); % assuming equal rows/category/exp
                        for expIdx = 1:length(exp)
                            rowRange = (1:nRowsPerExp) + (expIdx-1)*nRowsPerExp;
                            shuffled_matrix{expIdx}(categoryIdx{catIdx}, :) = shuffled_concat(rowRange, :);
                        end
                        
                    end

                    % Dimensionality reduction on the shuffled data
                    for expIdx = 1:length(exp)
                    
                        X_exp{expIdx} = shuffled_matrix{expIdx} - mean(shuffled_matrix{expIdx},1);  % center as before
                        [~, scores{expIdx}] = pca(X_exp{expIdx});

                    end


                    % -------------------- Procrustes alignment --------------------
                    aligned_tmp = cell(length(exp),1);
                    procrustes_distances = zeros(1,length(exp));
                    
                    reference_score = scores{2}; % Experiment 3 as reference
                    
                    for exp_i = 1:length(exp)
                        if exp_i == 2
                            aligned_tmp{exp_i} = reference_score;
                            procrustes_distances(exp_i) = 0;
                        else
                            [d, aligned_matrix_score, ~] = procrustes(reference_score, scores{exp_i}, 'Scaling', false);
                            aligned_tmp{exp_i} = aligned_matrix_score;
                            procrustes_distances(exp_i) = d;
                        end
                    end
                    Y_exp = aligned_tmp;
                    

                    % -------------------- Compute category centroids --------------------
                    centroids_all = cell(length(exp),1);
                    for exp_i = 1:length(exp)
                        for catIdx = 1:nCategories
                            centroids_all{exp_i}(catIdx,:) = mean(Y_exp{exp_i}(categoryIdx{catIdx},1:nDim),1);
                        end
                    end
                    
                    % -------------------- Compute Euclidean distances --------------------
                    mean_distance{perm} = zeros(nCategories,length(exp));

                    for exp_i = 1:length(exp)
                        for catIdx = 1:nCategories
                            idx = categoryIdx{catIdx};

                            X1 = Y_exp{exp_i}(idx,1:nDim);
                            X2 = Y_exp{2}(idx,1:nDim);

                            distances = sqrt(sum((X1 - X2).^2, 2));
                            mean_distance{perm}(catIdx,exp_i) = mean(distances);
            
                        end
                    end
                    
                    % -------------------- Compute Principal Angles --------------------
                    eigvecs = cell(nCategories,length(exp));
                    explainedVariance = cell(nCategories,length(exp));
                    for catIdx = 1:nCategories
                        for expIdx = 1:length(exp)
                            [eigvecs{catIdx,expIdx}, ~, ~, ~, explainedVariance{catIdx,expIdx}] = ...
                                pca(Y_exp{expIdx}(categoryIdx{catIdx},1:nDim));
                        end
                    end
                    
                    theta_perm = zeros(nCategories,length(exp));
                    for catIdx = 1:nCategories
                        for exp_i = 1:length(exp)
                            V0 = eigvecs{catIdx,exp_i}(:,1:2);
                            V1 = eigvecs{catIdx,2}(:,1:2);
                            cosTheta = planeAngle(V0(:,1),V0(:,2),V1(:,1),V1(:,2));
                            theta_perm(catIdx,exp_i) = acosd(cosTheta);
                        end
                    end
                    theta_all{perm} = theta_perm;
                    
                end 
                
                % -------------------- Save null distributions per subject --------------------
                null_distributions_ED{1, sub_i} = mean_distance;
                null_distributions_PA{1, sub_i} = theta_all;
                               
            end 

            save(fullfile(StatDir, outputName, 'ED', ['ED_' strtrim(list{iROI_test(ROI_i)}) '_' hemi{hemi_i} '_exp' num2str(Exp_selected) '_' surrogateMode '.mat']), 'null_distributions_ED')
            save(fullfile(StatDir, outputName, 'PA', ['PA_' strtrim(list{iROI_test(ROI_i)}) '_' hemi{hemi_i} '_exp' num2str(Exp_selected) '_' surrogateMode '.mat']), 'null_distributions_PA')
        
        else
            
            disp(['ROI: ' strtrim(list{iROI_test(ROI_i)}) ' - Hemi: ' hemi{hemi_i} ' already done'])
        end

    end 

    count = count + 1;

end 


% -------------------- Loop over hemispheres and ROIs --------------------
for hemi_i = 1:length(hemi)

    % Load observed data
    load(fullfile(StatDir, ['ED' hemi{hemi_i} '.mat']), 'euclidean_distance'); % observed ED
    load(fullfile(StatDir, ['PA' hemi{hemi_i} '.mat']), 'theta_all'); % observed ED

    for ROI_i = 1:length(iROI)
        % Load surrogate nulls
        load(fullfile(StatDir, outputName, 'ED', ['ED_' strtrim(list{iROI_test(ROI_i)}) '_' hemi{hemi_i} '_exp' num2str(Exp_selected) '_' surrogateMode '.mat']))
        load(fullfile(StatDir, outputName, 'PA', ['PA_' strtrim(list{iROI_test(ROI_i)}) '_' hemi{hemi_i} '_exp' num2str(Exp_selected) '_' surrogateMode '.mat']))

        % Initialize
        pValues_surrogate{ROI_i, hemi_i} = zeros(nCategories, 2);
        observed_diffs{ROI_i, hemi_i}   = zeros(nCategories, 2);

        for var_i = 1:2
            if var_i == 1
                x = theta_all; % PA
                null_dist_all = null_distributions_PA;
            else
                x = euclidean_distance; % ED
                null_dist_all = null_distributions_ED;
            end

            for catIdx = 1:nCategories
                % -------------------- Observed group difference --------------------
                for sub_i = 1:length(subjects)
                    exp1Att(sub_i,catIdx) = x{ROI_i, sub_i}(catIdx, 1); % Exp1
                    exp3Att(sub_i,catIdx) = x{ROI_i, sub_i}(catIdx, 3); % Exp3
                end
                diffs = exp1Att(:,catIdx) - exp3Att(:,catIdx);
                observed_group_diff = mean(diffs);
                observed_diffs{ROI_i, hemi_i}(catIdx, var_i) = observed_group_diff;

                % -------------------- Surrogate group diffs --------------------
                nPerms = length(null_dist_all{1,1});
                surrogate_group_diffs = zeros(nPerms,1);

                for p = 1:nPerms
                    surrogate_diffs = zeros(length(subjects),1);
                    for sub_i = 1:length(subjects)
                        dist1 = null_dist_all{1, sub_i}{p}(catIdx,1); % surrogate Exp1
                        dist3 = null_dist_all{1, sub_i}{p}(catIdx,3); % surrogate Exp3
                        surrogate_diffs(sub_i) = dist1 - dist3;
                    end
                    surrogate_group_diffs(p) = mean(surrogate_diffs);
                    surrogate_group_diffs(p) = real(surrogate_group_diffs(p));  % strips the zero imaginary part
                end

                % -------------------- p-value --------------------
                pValues_surrogate{ROI_i, hemi_i}(catIdx, var_i) = ...
                    mean(abs(surrogate_group_diffs) >= abs(observed_group_diff));
                z_val{ROI_i, hemi_i}(catIdx, var_i) = (observed_group_diff - mean(surrogate_group_diffs)) / std(surrogate_group_diffs);
           
            end
        end
    end
end

signif_mask = cell(size(pValues_surrogate));
for ROI_i = 1:length(iROI)
    for hemi_i = 1:length(hemi)
        for catIdx = 1:nCategories
            if pValues_surrogate{ROI_i, hemi_i}(catIdx,2) < alpha
                signif_mask{ROI_i, hemi_i}(catIdx) = true;
            else
                signif_mask{ROI_i, hemi_i}(catIdx) = false;
            end
        end
    end
end


% Extract significant results after FDR-correction
repeatedCategories = repmat(categoryNames, 1, length(iROI))';
repeatedLabels = repelem(list(iROI), size(categoryNames,2));

% Flatten all p-values into a single vector
p_all = cell2mat(pValues_surrogate); % Convert cell array to numeric matrix
results = [repeatedLabels, repeatedCategories, num2cell(p_all)];

p_all = p_all(:); % Flatten into a column vector
% Perform FDR correction using mafdr
q_all = mafdr(p_all, 'BHFDR', true); 

% Reshape corrected p-values back to the original 3x2 structure in each cell
q_matrix = reshape(q_all, [], 4);
q_cells = num2cell(q_matrix);
results_fdr = [repeatedLabels, repeatedCategories, q_cells];



%% Plot the results on the brain surface

z_perm = cell2mat(z_val); % Convert cell array to numeric matrix
surfaces = [5 6];

% Loop over each category
for surf_i = 1:length(surfaces)
    surface = surfaces(surf_i);

    for categoryIdx = 1:length(categoryNames)
        category = categoryNames{categoryIdx};
        
        for ii = 1:2
            if ii == 1 % Principal Angle
                indx1 = 3;
                indx2 = 5;
            else % Euclidian Distance
                indx1 = 4;
                indx2 = 6;
            end
    
            % Load p-values and t-values for the current category
            p_values = results_fdr(strcmp(results_fdr(:,2), category), :);
            p_values_lh = cell2mat(p_values(:,indx1)); % Extract FDR-corrected p-values
            p_values_rh = cell2mat(p_values(:,indx2)); % Extract FDR-corrected p-values
            p_values_all = [p_values_lh, p_values_rh];
        
            repeatedCategories = repmat(categoryNames, 1, length(iROI))';
            repeatedLabels = repelem(list(iROI), size(categoryNames,2));
            results = [repeatedLabels, repeatedCategories, num2cell(z_perm)];
            z_values = results(strcmp(results(:,2), category), :);
            z_values_lh = cell2mat(z_values(:,indx1)); % Extract FDR-corrected p-values
            z_values_rh = cell2mat(z_values(:,indx2)); % Extract FDR-corrected p-values
            z_values_all = [z_values_lh, z_values_rh];
        
            hSize = get_surfsize('fsaverage'); 
            hSizeIdx = [1, hSize(1); hSize(1)+1, sum(hSize)]; % Hemisphere indexing
        
            % Initialize p-value maps with NaN (or zeros) to store values for all ROIs
            p_map_lh = NaN(size(roiIdx, 1), 1);  % Left hemisphere
            p_map_rh = NaN(size(roiIdx, 1), 1);  % Right hemisphere
            z_map_lh = NaN(size(roiIdx, 1), 1);  % Left hemisphere
            z_map_rh = NaN(size(roiIdx, 1), 1);  % Right hemisphere
        
            for ROI_i = 1:length(iROI)
                % Get the indices of vertices belonging to each ROI in the Glasser Atlas
                indx_lh = (roiIdx(:,1) == iROI(ROI_i));
                indx_rh = (roiIdx(:,2) == iROI(ROI_i));
        
                % Assign the p-value to all vertices in the ROI (keeping previous values)
                p_map_lh(indx_lh) = p_values_all(ROI_i,1);
                p_map_rh(indx_rh) = p_values_all(ROI_i,2);
                z_map_lh(indx_lh) = z_values_all(ROI_i,1);
                z_map_rh(indx_rh) = z_values_all(ROI_i,2);
            end
        
            % Plot the results on the lateral surface of the brain
            vals = [z_map_lh; z_map_rh]; 
            vals_p = [p_map_lh; p_map_rh]; 
            vals(vals_p>alpha) = nan;
           
            n = 256;
            cmap = hot(n);
            cmap = cmap(1:round(n*0.9), :);   % remove top 10% (white part)
            cmap = interp1(linspace(0,1,size(cmap,1)), cmap, linspace(0,1,n)); % resample smoothly
            cmap = max(min(cmap,1),0);        % ensure all values in [0,1]            
        
            if sum(~isnan(vals)) == 0
                [~,~, rgbimg] = cvnlookup('fsaverage',surface,vals,[-1 0],cmap,[],[],[],{'rgbnan',1, 'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames', 0});
            else
                %[~,~, rgbimg] = cvnlookup('fsaverage',surf,vals,[min(vals)-0.0001 max(vals)],flipud(jet),[],[],[],{'rgbnan',1, 'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames', 0});
                [~,~, rgbimg] = cvnlookup('fsaverage',surface,vals,[-4.5 -2.5],cmap,[],[],[],{'rgbnan',1, 'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames', 0});
            end
            % Plot and save the image
            imshow(rgbimg);
            axis image off;
            axis off;
            
            % Setup color bar
            colormap(cmap)
            cb = colorbar('SouthOutside');
            set(gca,'FontSize',20)
            ylabel(cb,'z-values','Rotation',360);
            if sum(~isnan(vals)) == 0
                clim([-1 0]) % range of the colorbar    
            else
                clim([-4.5 -2.5])
            end
            
            if ii == 1
                if surface == 6
                    exportgraphics(gca, fullfile(StatDir, ['Surrogates_' category '_PA_tvalues.jpg']))
                else
                    exportgraphics(gca, fullfile(StatDir, ['Surrogates_' category '_PA_tvalues_medial.jpg']))
                end
            else
                if surface == 6
                    exportgraphics(gca, fullfile(StatDir, ['Surrogates_' category '_ED_tvalues.jpg']))
                else
                    exportgraphics(gca, fullfile(StatDir, ['Surrogates_' category '_ED_tvalues_medial.jpg']))
                end
            end        
        end
    end
end

close all;








% -------------------- Plot the results --------------------

% figure; hold on
% histogram(surrogate_group_diffs, 'Normalization', 'pdf', 'FaceColor', [0.7 0.7 0.7]);
% xline(observed_group_diff, 'r', 'LineWidth', 2);
% 
% xlabel('Group difference (Observed - Surrogate)');
% ylabel('Density');
% title(sprintf('%s-%s, Cat%d, %s', ROI_name, hemi_name, catIdx, var_name));
% legend('Surrogate distribution','Observed');
% 
% 
% figure;
% histogram(surrogate_group_diffs, 40, 'Normalization','pdf');
% hold on;
% xline(observed_group_diff, 'r', 'LineWidth', 2);
% xlabel('Group diff'); ylabel('Density');
% title(sprintf('Surrogate null (n=%d) with observed (red)', nPerms_actual));
% hold off;
