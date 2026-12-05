function [x] = xASL_stat_GetROIstatistics(x)
%xASL_stat_GetROIstatistics Compute statistics for each ROI.
%
% FORMAT: [x] = xASL_stat_GetROIstatistics(x)
%
% INPUT:
%   x                            - struct containing statistical pipeline environment parameters (REQUIRED)
%   x.S.InputMasks               - ROI masks to compute statistics for (REQUIRED)
%   x.S.masks.WBmask             - WholeBrain mask (REQUIRED)
%   x.S.InputDataStr             - prefix of data files (i.e. before SubjectSession
%                                  name), to specify which data to compute ROI
%                                  statistics for (e.g. 'qCBF', 'M0' 'mrc1T1') (REQUIRED)
%   x.S.NamesROI                 - names of ROIs (REQUIRED)roiC
%   x.S.SubjectWiseVisualization - true to visualize effect of PVC expansion & ROI
%                                  creation. Takes computational time
%                                  (OPTIONAL, DEFAULT=off)
%   x.S.ASL                      - true for ASL data, which will take into account its limited resolution
%                                  & regions of poor SNR: apply PVC, PVC expansion, avoid too
%                                  small ROIs, add vascular & susceptibility artifacts masks (OPTIONAL, DEFAULT=true)
%   x.S.bMasking        - vector specifying if we should mask a ROI with a subject-specific mask
%                       (1 = yes, 0 = no)
%                       [1 0 0 0] = susceptibility mask (either population-or subject-wise)
%                       [0 1 0 0] = vascular mask (only subject-wise)
%                       [0 0 1 0] = subject-specific tissue-masking (e.g. pGM>0.5)
%                       [0 0 0 1] = WholeBrain masking (used as memory compression)
%                       [0 0 0 0] = no masking at all
%                       [1 1 1 1] = apply all masks
%                       Can also be used as boolean, where
%                       1 = [1 1 1 1]
%                       0 = [0 0 0 0]
%                       Can be useful for e.g. loading lesion masks outside the GM
%                       (OPTIONAL, DEFAULT=1)
%   x.S.bWMH           - boolean specifying if we should mask a ROI with pvWMH (by subtracting pvWMH in ASL resolution)
%                        true = include WMH (no masking), false = exclude WMH (OPTIONAL, DEFAULT=false)
%   x.S.TissueMaskingLocal - value specifying which subject-wise tissue type we will mask with. Cannot be a vector
%                        (loop outside this function for multiple tissue types)
%                        'GM' = gray matter (GM)
%                        'WM' = white matter (WM)
%                        'GM+WM' = whole brain (GM+WM), legacy version was 'WB'
%                        'CSF' = cerebrospinal fluid (CSF)
%                        'GM+WM+CSF' = whole brain including CSF
%                        (REQUIRED, single value)
%                        Cannot be a vector. Iterate outside this function over multiple x.S.Atlases-x.S.TissueMaskingLocal combinations.
%                        Note that a ROI needs to have a minimal volume. So a deepWM ROI for which pvGM is requested will be skipped.
%   x.S.TissueThresholdLocal - local threshold value (0-1) for thresholding the primary tissue before calculating statistics
%
%
% OUTPUT:
%   x                            - same as input
%   x.S.SubjectSessionID 		 - %   x.S.SubjectSessionID       - names of the Subject/Sessions in the order of x.S.SetsID/x.S.DAT
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% DESCRIPTION: This function computes mean and spatial CoV for each ROI,
%              in a [1.5 1.5 1.5] mm MNI space,
%              with several ASL-specific adaptions:
%
%              0. Administration
%              0.a Manage masking
%              0.b Native space atlas input
%              0.c Determine whether group mask exists
%              1. Skip ROI masks that are smaller than 1 mL
%                 as this would be too noisy for ASL (ignored when x.S.IsASL==false)
%              2. Expand each ROI mask such that it has sufficient WM
%                 content (skipped when IsASL==false)
%              3. Create for each ROI mask a left, right and bilateral copy
%              4. Iterate over all subjects:
%              - a) Load partial volume maps
%              - b) Correct for WMH SEGM -> IS THIS STILL REQUIRED???
%              - c) Load data
%              - d) Show ROIs projected on ASL image
%              - e) Actual data computations
%                    Partial Volume Correction (PVC) options:
%                    PVC==0 -> perform masking only, no regression
%                    PVC==1 -> single compartment regression, for pGM
%                    PVC==2 -> dual compartment regression for pGM & pWM (i.e. normal
%                               PVC)
%                    Here we mask out susceptibility artifacts (including
%                    outside FoV) for all ASL computations, and also mask
%                    out vascular artifacts for computing the mean.
%              5. Housekeeping
%
%              While other artifacts/FoV can be masked out on population
%              level (i.e. >0.95 subjects need to have a valid signal in a
%              certain voxel), vascular artifacts differ too much in their
%              location between subjects, so we mask this on subject-level.
%
%               Note that the words "mask" and "ROI" are used
%               interchangeably throughout this function, where they can
%               have a different or the same meaning
%
%               PM: WE COULD CHANGE THIS, INTO MASK BEING USED TO EXCLUDE
%               VOXELS AND ROI FOR INCLUDING VOXELS
%
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% EXAMPLE:      x = xASL_stat_GetROIstatistics(x);
% __________________________________
% SPDX-License-Identifier: Apache-2.0
% ExploreASL; see permissions and limitations at https://github.com/ExploreASL/ExploreASL/blob/main/LICENSE
% __________________________________

%% ------------------------------------------------------------------------------------------------------------
%% 0 Administration

[nSessions, bSessionsMissing, listSessions] = xASL_adm_GetPopulationSessions(x); % obtain sessions & number of sessions

if nSessions~=x.dataset.nSessions
    warning('Not all sessions/runs seem correctly processed in the ASL module');
end

%%% Dealing with native space specific issues
if x.S.InputNativeSpace
	% For native space, it could happen that ROIs/Atlases are not saved for all subjects/sessions, so while setting up, 
	% we need to load the first existing one
	indExistSubject = 0;
	bExistingSession = 0;

	while (indExistSubject < x.dataset.nSubjects) && ~bExistingSession
		% Go through subjects and sessions until we find an existing atlas/ROI
		indExistSubject = indExistSubject + 1;
		indExistSession = 0;
		while (indExistSession < length(listSessions)) && ~bExistingSession
			indExistSession = indExistSession + 1;
			if xASL_exist(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{indExistSubject},listSessions{indExistSession},[x.S.InputAtlasNativeName '.nii']), 'file')
				bExistingSession = 1;
			end
		end
	end

	% Native space
	x.S.masks.WBmask = xASL_io_Nifti2Im(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{indExistSubject},listSessions{indExistSession},[x.S.InputAtlasNativeName '.nii']));
	x.S.masks.WBmask = sum(x.S.masks.WBmask,4) > 0;
	x.LeftMask = xASL_io_Nifti2Im(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{1},listSessions{1},'LeftRight_Atlas.nii'));
	x.LeftMask = x.S.masks.WBmask & (x.LeftMask == 1) > 0;
else
	% Standard space
	x.LeftMask = x.S.masks.WBmask;
	x.LeftMask(1:60,:,:) = 0;
end

if iscell(x.S.InputDataStr)
    x.S.InputDataStr = x.S.InputDataStr{1};
end

x.S = RemoveSuffixes(x.S); % Remove previous output_ID suffixes

if ~isfield(x,'LabEffNorm')
    x.LabEffNorm = false; % default
end

if ~isfield(x.S,'NamesROI')
	warning('No ROIs found');
	return;
end


%% 0.a Manage masking
if ~isfield(x.S,'bMasking') || isempty(x.S.bMasking)
	if x.S.bSubjectSpecificROI
		% For Specific ROIs - Lesion and ROI provided on the input, we do not superimpose additional masks by default
		warning('Calculating statistics for subject-specific lesions or ROIs -> disabling all masks: susceptibility regions will not be masked, vascular artifacts may be included.');
		bMasking = [0 0 0 0];
	else % The standard default applies all masks
		bMasking = [1 1 1 1];
	end
elseif isequal(x.S.bMasking, 1)	
	bMasking = [1 1 1 1];
elseif isequal(x.S.bMasking, 0)
    bMasking = [0 0 0 0];
else
	bMasking = x.S.bMasking;
end

if ~x.S.IsASL
    bMasking(3) = 0; % disable tissue masking - this is done in all cases
end

if x.S.InputNativeSpace
	bMasking(1) = 0; % disable susceptibility masking always for native space analysis
end

if ~isfield(x.S, 'bWMH')
    x.S.bWMH = false; % by default, WMH are excluded from all ROIs
end

% Print the applied masking settings
fprintf('\n%s\n', 'We will apply the following ASL masking:');

if bMasking(1)==1
    fprintf('%s\n', 'susceptibility mask: enabled');
else
    fprintf('%s\n', 'susceptibility mask: disabled');
end
if bMasking(2)==1
    fprintf('%s\n', 'vascular mask: enabled');
else
    fprintf('%s\n', 'vascular mask: disabled');
end
if bMasking(3)==1
    fprintf('%s\n', 'tissue-specific mask: enabled');
else
    fprintf('%s\n', 'tissue-specific mask: disabled');
end

% bMasking(4) was whole-brain masking, because a whole-brain mask, a few times dilated, was used for data reduction; to bring an image down to a column
% Since we do not use this anymore, the use of this mask is moot.
% If a user wants a whole-brain mask, the tissue-specific mask should be changed from GM or WM to WB

if x.S.bWMH==1
    fprintf('%s\n', 'pvWMH ignored & included in all ROIs (affects mainly WM ROIs)');
else
    fprintf('%s\n', 'pvWMH excluded from all ROIs (affects mainly WM ROIs)');
end
fprintf('\n');


%% 0.a2 Add TissueMasking to ROI name
bWarnedPVWMH = false;
namesROIlocal = x.S.NamesROI;

%% 0.b Native space atlas input
if x.S.InputNativeSpace
	x.S.InputMasks = xASL_io_Nifti2Im(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{indExistSubject},listSessions{indExistSession},[x.S.InputAtlasNativeName '.nii']));
	if x.S.bSubjectSpecificROI
		% For subject specific atlases - they are 4D probabilistic PV maps

        % No need to mask with x.S.masks.WBmask -> this is an all-encompassing mask, so can be skipped

	else 
		% For standard atlases - 4D binary masks
		atlasN = max(x.S.InputMasks,[],'all');
		inputAtlasTmp = x.S.InputMasks;
		x.S.InputMasks = false([size(inputAtlasTmp), atlasN]);
		for kk = 1:atlasN
			x.S.InputMasks(:,:,:,kk) = (inputAtlasTmp == kk);
		end

		if ~isempty(strfind(x.S.InputAtlasNativeName,'Hammers'))
			namesROIs2Merge{1} = {'middle_frontal_gyrus','superior_frontal_gyrus','inferior_frontal_gyrus'};
			namesROIs2Merge{2} = {'lateral_orbital_gyrus','medial_orbital_gyrus','posterior_orbital_gyrus','anterior_orbital_gyrus'};
			namesROIsJoint = {'middle+superior+inferior_frontal_gyrus','lateral+medial+posterior+anterior_orbital_gyrus'};
		else
			namesROIs2Merge = [];
			namesROIsJoint = [];
		end

		% Amend the new atlas names, change the actual atlas for each subject alone
		for rr = 1:length(namesROIs2Merge)
			atlasN = atlasN + 1;
			namesROIlocal{atlasN} = namesROIsJoint{rr};
		end
	end

else
	x.S.InputMasks = logical(x.S.InputMasks);
end

%% 0.c Determine whether group mask exists
if ~x.S.InputNativeSpace
	if isfield(x.S,'MaskSusceptibility') && any(x.S.MaskSusceptibility == false, 'all') % Masks with all 1 are also not considered as group masks
		HasGroupSusceptMask = true;
	else
		HasGroupSusceptMask = false;
	end
end

if bMasking(1)==1
    if HasGroupSusceptMask
        fprintf('Using population-based susceptibility mask...\n');
    else
        fprintf('Using subject-specific susceptibility mask...\n');
    end
end

fprintf('%s\n',['Preparing ROI-based ' x.S.output_ID ' statistics:']);

output_ID_noDate = regexprep(x.S.output_ID, ['_n-\d+_' strrep(date, '-', '') '$'], '');

%if x.S.IsASL
    %% ------------------------------------------------------------------------------------------------------------
    %% 1. For all ROIs, skip ROIs smaller than 1 mL (296 voxels @ 1.5x1.5x1.5 mm)
	if ~isfield(x.S, 'MinimalROIVolume') % We use this user-specific field by default
        x.S.MinimalROIVolume = 1; % 1 mL
	end
    
	% Initialize the voxel size, which is always the same for standard space, but study-specific for native space
    %% -> PM: NOTE THAT THIS MAY VARY BETWEEN SCANS, WITHIN THE SAME STUDY
	if x.S.InputNativeSpace
		VoxelSize = xASL_io_ReadNifti(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{indExistSubject},listSessions{indExistSession},[x.S.InputAtlasNativeName '.nii']));
		VoxelSize = [norm(VoxelSize.mat(1:3,1)), norm(VoxelSize.mat(1:3,2)), norm(VoxelSize.mat(1:3,3))];
	else
		VoxelSize = [1.5 1.5 1.5];
	end
	if x.S.bSubjectSpecificROI
		MinVoxels = 0; % For Lesions and ROIs we don't set a minimal ROI size
    else

		MinVoxels = round(1000*x.S.MinimalROIVolume/prod(VoxelSize)); % 1 mL (e.g., 296 voxels @ 1.5x1.5x1.5 mm)
	end

    fprintf('\n\n');
    fprintf('%s\n', ['Assuming voxel size ' num2str(VoxelSize(1)) 'x' num2str(VoxelSize(2)) 'x' num2str(VoxelSize(3)) ' mm^3']);
    fprintf('%s\n', ['Using a minimal ROI volume of ' num2str(x.S.MinimalROIVolume) ' mL, which is a minimal number of ' xASL_num2str(MinVoxels) ' voxels']);


	if ~x.S.InputNativeSpace
		SumList = squeeze(sum(x.S.InputMasks>0.5,[1 2 3]));
		SumList = SumList > MinVoxels;
		if size(SumList,1)==1
			SumList = SumList';
		end
	end
%end

bDoOnceROIPVEC  = 1;
bDoOnceROILR    = 1;
bDoOnceROIStart = 1;

for iSubject=1:x.dataset.nSubjects

    %% =======================================================================================================
    %% PM QUICK AND DIRTY SOLUTION TO LOAD SUBJECT-WISE ATLASES, THIS GOES OUT OF THIS CODE IN THE NEAR FUTURE
    %% =======================================================================================================

	% For subject-specific atlases, a new atlas is loaded for each subject
	if x.S.bSubjectSpecificROI
		% Save the Path without subject to a temporary variable
		tempPath = x.S.InputAtlasPath;
		% Add subject name to the atlas path to create a subject-specific atlas
		x.S.InputAtlasPath = [x.S.InputAtlasPath x.SUBJECTS{iSubject} '.nii'];

		% In case the subject-specific atlas exists, then load it
		if xASL_exist(x.S.InputAtlasPath, 'file')
			% Load the atlas
			x = xASL_stat_AtlasForStats(x);
			bDoOnceROILR = 1; % We will need to split it to Left/Right/Bilateral again
		else
			% We don't need to reload the ROI names as their definition was loaded previously
			% We only take the standard atlas after IM2Columns and set values to FALSE - FALSE instead of NaN
			% is used is that mask is logical
			x.S.InputMasks(:) = false;
			fprintf('%s %s \n %s','No ROIs found for subject: ', x.S.InputAtlasPath, 'Using an empty mask');
		end
		% Restore the path without subject name
		x.S.InputAtlasPath = tempPath;
	end

    %% =======================================================================================================
    %% PM QUICK AND DIRTY SOLUTION TO LOAD SUBJECT-WISE ATLASES, THIS GOES OUT OF THIS CODE IN THE NEAR FUTURE
    %% =======================================================================================================

	for iSess=1:nSessions
		% ID (which name, group etc), all for identification
		% Subject_session definition
		SubjSess = (iSubject-1)* nSessions +iSess;
		if bSessionsMissing
			x.S.SubjectSessionID{SubjSess,1} = x.SUBJECTS{iSubject};
            TotalRows = x.dataset.nSubjects;
		else
			x.S.SubjectSessionID{SubjSess,1} = [x.SUBJECTS{iSubject} '_' listSessions{iSess}];
			% The number of sessions has to be consistent with the detected one. E.g., if the original dataset/study has 2 sessions, but only session 2 was succesfully processed for all participants,
			% then we want to perform statistics for nSessions == 1 and not x.dataset.nSessions == 2. Note that in this example, it would perform
            % statistics for ASL_2 only.
            TotalRows = x.dataset.nSubjects * nSessions; 
		end
        
		if x.S.IsASL
			%% ------------------------------------------------------------------------------------------------------------
			%% 2. For all ROIs, expand ROIs to contain sufficient pWM for PVEc
			%  And this can also be used for the PVC==0 results, which are masked
			%  by individual pGM anyway. This actually could improve individual accuracy/precision,
			%  since it weighs more to the individual masking, compared to the
			%  original atlas which was more narrow around the GM, weighing more
			%  towards an atlas-based masking. However, these results didn"t seem
			%  to change much
			if x.S.InputNativeSpace
                %% MASKS ARE LOADED HERE PER SUBJECT, BUT THEY MAY BE PV MAPS INSTEAD OF ROIs
                %% THIS CAN BE MISLEADING; NOT REALLY CLEAR HOW THIS WORKS WITH THE 4RD & 5TH DIMENSIONS
                %% WHICH ARE REDUCED FURTHER DOWN INTO 4 DIMENSIONS ONLY

				% Reload the previous masks for this subject/session
				if ~xASL_exist(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject},listSessions{iSess},[x.S.InputAtlasNativeName '.nii']),'file')
					fprintf('%s\n',[fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject},listSessions{iSess},[x.S.InputAtlasNativeName '.nii']) ' missing...']);
					continue;
				end

				x.S.masks.WBmask = xASL_io_Nifti2Im(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject},listSessions{iSess},[x.S.InputAtlasNativeName '.nii']));
				x.S.masks.WBmask = sum(x.S.masks.WBmask,4) > 0;
				x.LeftMask = xASL_io_Nifti2Im(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject},listSessions{iSess},'LeftRight_Atlas.nii'));
				x.LeftMask = (x.S.masks.WBmask .* (x.LeftMask == 1)) > 0;

				x.S.InputMasks = xASL_io_Nifti2Im(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject},listSessions{iSess},[x.S.InputAtlasNativeName '.nii']));

				if ~x.S.bSubjectSpecificROI % For subject specific atlases - they are a 4D collection of non-binary PV maps
                    atlasN = max(x.S.InputMasks, [], 'all');
					inputAtlasTmp = x.S.InputMasks;
					x.S.InputMasks = false([size(x.LeftMask), atlasN]);
					for kk = 1:atlasN
						x.S.InputMasks(:,:,:,kk) = inputAtlasTmp == kk;
					end

					for rr = 1:length(namesROIs2Merge)
						atlasN = atlasN + 1;
						x.S.InputMasks(:,:,:,atlasN) = zeros(size(x.S.masks.WBmask));
						for qq = 1:length(namesROIs2Merge{rr})
							for pp = 1:(atlasN-1)
								if ~isempty(strfind(namesROIlocal{pp},namesROIs2Merge{rr}{qq}))
									x.S.InputMasks(:,:,:,atlasN) = (x.S.InputMasks(:,:,:,atlasN) + x.S.InputMasks(:,:,:,pp))>0;
								end
							end
						end
					end
				end

				x.dir.SUBJECTDIR = fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject});
				x.dir.SESSIONDIR = fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject},listSessions{iSess});
				x = xASL_init_FileSystem(x);

				
				pGM_MNI = xASL_io_Nifti2Im(x.P.Path_PVgm);
				pWM_MNI = xASL_io_Nifti2Im(x.P.Path_PVwm);
				%if exist(x.P.Path_PVcsf, 'file')
				%	pCSF_MNI = xASL_io_Nifti2Im(x.P.Path_PVcsf);
				%else
				%	pCSF_MNI = max(0,ones(size(pGM_MNI))-pGM_MNI-pWM_MNI);
				%end

				% Calculate ROI size for each atlas
				SumList = squeeze(sum(x.S.InputMasks>0.5,[1,2,3]));
				SumList = SumList>MinVoxels;
				if size(SumList,1)==1
					SumList = SumList';
				end
				
				if strcmp(x.S.TissueMaskingLocal, 'GM')
					for iROI=1:size(x.S.InputMasks,4)
						for iMask=1:size(x.S.InputMasks,5)
							if sum(SumList(iROI,iMask))~=0 % skip empty ROIs
								x.S.InputMasks(:,:,:,iROI,iMask) = xASL_im_CreatePVEcROI(x,x.S.InputMasks(:,:,:,iROI,iMask)>0.5, pGM_MNI, pWM_MNI);
							else
								numVoxels = sum(x.S.InputMasks(:,:,:,iROI,iMask)>0.5, 'all');
								fprintf('\n');
								fprintf('%s\n', ['Current ROI ' namesROIlocal{iROI} ' only contains ' xASL_num2str(numVoxels) ' voxels, so this ROI will be skipped']);
								fprintf('%s\n\n', 'Consider reducing the minimal ROI volume by lowering x.S.MinimalROIVolume to also evaluate this ROI');
							end
						end
					end
				end
			else
				if bDoOnceROIPVEC && x.S.bSubjectSpecificROI == false && strcmp(x.S.TissueMaskingLocal, 'GM')
					pGM_MNI = xASL_io_Nifti2Im(fullfile(x.D.MapsSPMmodifiedDir, 'rc1T1_ASL_res.nii'));
					pWM_MNI = xASL_io_Nifti2Im(fullfile(x.D.MapsSPMmodifiedDir, 'rc2T1_ASL_res.nii'));

					%if exist(fullfile(x.D.MapsSPMmodifiedDir, 'rc3T1_ASL_res.nii'), 'file')
					%	pCSF_MNI = xASL_io_Nifti2Im(fullfile(x.D.MapsSPMmodifiedDir, 'rc3T1_ASL_res.nii'));
					%else
					%	pCSF_MNI = max(0,ones(size(pGM_MNI))-pGM_MNI-pWM_MNI);
					%end
					
					fprintf('Expanding ROIs with WM for PVC:    ');
					for iROI=1:size(x.S.InputMasks,4)
						xASL_TrackProgress(iROI,size(x.S.InputMasks,4));
						for iSubject=1:size(x.S.InputMasks,5)  % in case of subject-specific masks, the 5th dimension is subject
							if sum(SumList(iROI,iSubject))~=0 % skip empty ROIs
								x.S.InputMasks(:,:,:,iROI,iSubject) = xASL_im_CreatePVEcROI(x,x.S.InputMasks(:,:,:,iROI,iSubject), pGM_MNI, pWM_MNI);
							else
								fprintf('\n');
								numVoxels = sum(x.S.InputMasks(:,:,:,iROI,iSubject), 'all');
								fprintf('%s\n', ['Current ROI ' namesROIlocal{iROI} ' only contains ' xASL_num2str(numVoxels) ' voxels, so this ROI will be skipped']);
								fprintf('%s\n\n', 'Consider reducing the minimal ROI volume by lowering x.S.MinimalROIVolume to also evaluate this ROI');
							end
						end
					end
					fprintf('\n');
					bDoOnceROIPVEC = 0;
				end
			end
		end

		%% 3. Create for each ROI mask a left, right and bilateral copy
		%  Time is in file loading, not the computation;
		% It assumes atlas symmetry though, which is true for most atlases
		% For individual atlases (e.g. Lesion/ROI) this part may be skipped
		if bDoOnceROILR
			namesROIuse = {''};
			for iR=1:length(namesROIlocal)
				namesROIuse{iR*3-2} = [namesROIlocal{iR} '_' strrep(x.S.TissueMaskingLocal,'+','_') '_B'];
				namesROIuse{iR*3-1} = [namesROIlocal{iR} '_' strrep(x.S.TissueMaskingLocal,'+','_') '_L'];
				namesROIuse{iR*3-0} = [namesROIlocal{iR} '_' strrep(x.S.TissueMaskingLocal,'+','_') '_R'];
			end
		end
		if x.S.InputNativeSpace || bDoOnceROILR
			NewSize = [size(x.S.InputMasks,1) size(x.S.InputMasks,2) size(x.S.InputMasks,3) size(x.S.InputMasks,4)*3 size(x.S.InputMasks,5)];
			InputMasksTemp = x.S.InputMasks;

			if x.S.bSubjectSpecificROI
				x.S.InputMasks = zeros(NewSize);
            else
                x.S.InputMasks = false(NewSize);
            end

			for iMask = 1:size(InputMasksTemp,4)
				for iSubject = 1:size(InputMasksTemp,5) % in case of subject-specific masks, the 5th dimension is subject
					x.S.InputMasks(:,:,:,(iMask-1)*3+1, iSubject) = InputMasksTemp(:,:,:,iMask, iSubject);
					x.S.InputMasks(:,:,:,(iMask-1)*3+2, iSubject) = InputMasksTemp(:,:,:,iMask, iSubject) .* x.LeftMask;
					x.S.InputMasks(:,:,:,(iMask-1)*3+3, iSubject) = InputMasksTemp(:,:,:,iMask, iSubject) .* (~x.LeftMask);
				end
			end

			bDoOnceROILR = 0;
		end

		%% 4. Iterate over all subjects
		if bDoOnceROIStart
			fprintf('\n%s\n','Computing ROI data:   ');
			bDoOnceROIStart = 0;
		end
		
        % Deal with SubjectSpecificMasks
	    if size(x.S.InputMasks,5)>1
		    SubjectSpecificMasks = x.S.InputMasks(:,:,:,:,iSubject);
        else
            SubjectSpecificMasks = x.S.InputMasks(:,:,:,:,1);
	    end

        %% Initialize all values, also for missing subjects & ROIs
        % If all subjects/ROIs were missing (or no subjects have a specific image), this will be skipped in xASL_wrp_GetROIstatistics
		% Initialize output data matrix [subject/session ROI-statistics] with NaNs
        nROIs = size(SubjectSpecificMasks,4);
        
        x.S.DAT_sum_PVC0(SubjSess,1:nROIs) = NaN;

        x.S.DAT_mean_PVC0(SubjSess,1:nROIs) = NaN;
	    x.S.DAT_mean_PVC1(SubjSess,1:nROIs) = NaN;
	    x.S.DAT_mean_PVC2(SubjSess,1:nROIs) = NaN;

        x.S.DAT_median_PVC0(SubjSess,1:nROIs) = NaN;
        
        x.S.DAT_CoV_PVC0(SubjSess,1:nROIs) = NaN;
	    x.S.DAT_CoV_PVC2(SubjSess,1:nROIs) = NaN;

        x.S.DAT_VolumeROI_CoV(SubjSess,1:nROIs) = NaN;
        x.S.DAT_VolumeROI_Mean(SubjSess,1:nROIs) = NaN;
        x.S.DAT_CNR_CoV(SubjSess,1:nROIs) = NaN;
        x.S.DAT_CNR_Mean(SubjSess,1:nROIs) = NaN;

        x.S.DAT_Diff_CoV_PVC0(SubjSess,1:nROIs) = NaN;
        x.S.DAT_Diff_CoV_PVC1(SubjSess,1:nROIs) = NaN;
        x.S.DAT_Diff_CoV_PVC2(SubjSess,1:nROIs) = NaN;

        x.S.DAT_CoV4D_mean_PVC0(SubjSess,1:nROIs) = NaN;
        x.S.DAT_CoV4D_sd_PVC0(SubjSess,1:nROIs) = NaN;
        x.S.DAT_diffCoV4D_mean_PVC0(SubjSess,1:nROIs) = NaN;
        x.S.DAT_diffCoV4D_sd_PVC0(SubjSess,1:nROIs) = NaN;

        x.S.DAT_LabelSliceLocation4D_tMean_PVC0(SubjSess,1:nROIs) = NaN;
        x.S.DAT_LabelSliceLocation4D_tSD_PVC0(SubjSess,1:nROIs) = NaN;
        x.S.DAT_LabelsCoV_SliceLocation_tSD_PVC0(SubjSess,1:nROIs) = NaN;
        x.S.DAT_SlicetSD_SliceLocation_PVC0(SubjSess,1:nROIs) = NaN;

		if iSess == 1
			xASL_TrackProgress(iSubject, x.dataset.nSubjects);
		end

        % Define PV map paths
		% Run this only once for the first session for the standard space mode, because all share the same maps
		if x.S.InputNativeSpace
            PathGM = x.P.Path_PVgm;
            PathWM = x.P.Path_PVwm;
            PathCSF = x.P.Path_PVcsf;
            PathWMH = x.P.Path_PVwmh;
        else
            PathGM = fullfile(x.D.PopDir, ['PV_pGM_' x.SUBJECTS{iSubject} '.nii']);
            PathWM = fullfile(x.D.PopDir, ['PV_pWM_' x.SUBJECTS{iSubject} '.nii']);
            PathCSF = fullfile(x.D.PopDir, ['PV_pCSF_' x.SUBJECTS{iSubject} '.nii']);
            PathWMH = fullfile(x.D.PopDir, ['PV_WMH_SEGM_' x.SUBJECTS{iSubject} '.nii']);
        end

        if x.S.InputNativeSpace || iSess == 1 % for standard space, only reload this for each first session
	        if x.S.IsASL
		        %% 4.a Load partial volume maps
                if xASL_exist(PathGM, 'file')
			        pGM = xASL_io_Nifti2Im(PathGM);
		        else
			        fprintf('%s\n',[PathGM ' missing...']);
                    pGM = []; % initialize this to avoid using previous subject's image
			        continue;
		        end
        
		        if xASL_exist(PathWM,'file')
			        pWM = xASL_io_Nifti2Im(PathWM);
		        else
			        fprintf('%s\n',[PathWM ' missing...']);
                    pWM = []; % initialize this to avoid using previous subject's image
			        continue;
		        end
        
		        if xASL_exist(PathCSF, 'file')
			        pCSF = xASL_io_Nifti2Im(PathCSF);
		        else
			        pCSF = max(0, ones(size(pWM)) - pGM - pWM);
		        end
        
		        %% 4.b Correct for WMH SEGM
		        if ~x.S.bWMH && xASL_exist(PathWMH, 'file')
			        pWMH = xASL_io_Nifti2Im(PathWMH);
			        % we take sqrt(pWMH) to mimic the effective resolution of ASL (instead of smoothing)
			        pWMH(pWMH<0) = 0;
			        pGM = max(0, pGM - pWMH);
			        pWM = max(0, pWM - pWMH);
			        pCSF = max(0, pCSF - pWMH);
		        end
	        end
        end

		% Here starts the real repetition for all session for the standard space mode
		% for iSess=1:nSessions % NB this is not x.nSession
		% but the one above that can be forced to a single nSessions
		% in case of volume or TT or ATT


		%% 4.c Load data
        Data3DIm = []; % initialize empty variable
		Data4DIm = []; % initialize empty variable
        VascularMask = []; % initialize empty variable

		% Configure the file names for native/standard space analysis
		if x.S.InputNativeSpace
			filePathDir = x.dir.SESSIONDIR;
			% Some DataTypes have a prefix in standard space but not in native space: e.g., qCBF and rc1T1
			if isempty(regexp(x.S.InputDataStr(1), '(q|r)', 'once'))
				filePathDataStr = x.S.InputDataStr;
			else
				filePathDataStr = x.S.InputDataStr(2:end);
			end

            FilePath_VascularMask = fullfile(x.dir.SESSIONDIR, 'MaskVascular.nii');

			filePathSubject = '';
		else
			filePathDir = x.D.PopDir;
			filePathDataStr = x.S.InputDataStr;
			filePathSubject = ['_' x.S.SubjectSessionID{SubjSess,1}];
            FilePath_VascularMask = fullfile(filePathDir, ['MaskVascular' filePathSubject '.nii']);
		end

        % Load the 3D image file
		FilePath = fullfile(filePathDir, [filePathDataStr filePathSubject '.nii']);
		if xASL_exist(FilePath, 'file')
			Data3DIm = xASL_io_Nifti2Im(FilePath,[121 145 121]);
			Data3DIm(isinf(Data3DIm)) = NaN;
		end

		% Also load the 4D variant if it exists
		FilePath4D = fullfile(filePathDir, [filePathDataStr '4D' filePathSubject '.nii']); % We write it general, but it will only exist for CBF
		if xASL_exist(FilePath4D, 'file')
			Data4DIm = xASL_io_Nifti2Im(FilePath4D);
		end

		if bMasking(2)==1 % Load vascular mask (this is done subject-wise)
			if xASL_exist(FilePath_VascularMask,'file')
				VascularMask = logical(xASL_io_Nifti2Im(FilePath_VascularMask));
            else
                warning(['Vascular mask missing: ' FilePath_VascularMask]);
                fprintf('%s\n', 'Disabling vascular mask for this subject. Note that this may introduce difference between subjects');
			end
		end

        if isempty(Data3DIm)
            warning('Something went wrong loading the data, verify if the data are correctly processed and present in the population folder');
        end

        if isempty(VascularMask)
            if x.S.InputNativeSpace
                VascularMask = ones(size(Data3DIm));
            else
                VascularMask = x.S.masks.WBmask;
            end
        end



		%% 4.d Show ROIs projected on ASL image
        % This is after expansion with WM for PVC
		LabelIM = xASL_vis_Convert4D_3D_atlas(SubjectSpecificMasks(:,:,:, 1:3:end));
		fileName = [output_ID_noDate '_' x.S.SubjectSessionID{SubjSess,1}];
        
        xASL_stat_VisualizeSubjectWiseROI(x, LabelIM, Data3DIm, fileName);

		%         % Labeling efficiency normalization
		%         if  x.LabEffNorm; temp = xASL_im_NormalizeLabelingTerritories( temp, logical(x.masks.Data.data(:,iSub,1)), x); end

        
		%% 4.e Actual data computations

		SusceptibilityMask = x.S.masks.WBmask; % default = no susceptibility mask
        if bMasking(1)==1
            if x.S.InputNativeSpace
				fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject},listSessions{iSess},'MaskSusceptibility_Atlas.nii');
                if xASL_exist(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject},listSessions{iSess},'MaskSusceptibility_Atlas.nii'))
                    SusceptibilityMask = logical(xASL_io_Nifti2Im(fullfile(x.dir.xASLDerivatives,x.SUBJECTS{iSubject},listSessions{iSess},'MaskSusceptibility_Atlas.nii')));
                end
            else
                if HasGroupSusceptMask % use population-based susceptibility mask
                    SusceptibilityMask = x.S.MaskSusceptibility;
                else % fall back to try subject-wise Susceptibility Masks
                    FilePath = fullfile(x.D.PopDir, ['rMaskSusceptibility_' x.S.SubjectSessionID{SubjSess,1} '.nii']);
                    if xASL_exist(FilePath,'file')
                        SusceptibilityMask = logical(xASL_io_Nifti2Im(FilePath));
                    else
                        if x.S.IsASL
                            fprintf('%s\n',[FilePath ' missing...']);
                        end
                        if isfield(x.S,'MaskSusceptibility')
                            SusceptibilityMask = x.S.MaskSusceptibility;
                        elseif x.S.IsASL % fall back to legacy/backward compatibility  option
                            warning('No susceptibility mask found, using legacy option, no susceptibility masking');
                        end
                    end
                end
            end
        end
        
        % Now fill with data
		for iROI=1:size(SubjectSpecificMasks,4)

            % Swap tissue compartments if needed (this is easier scripting-wise)
			%
			% With ASL normally we are interested in GM only
			% which is why we, by default, compute the pGM of a ROI throughout this script
			% For the case of WholeBrain or WM, we swap the tissue compartments
			% such that the pGM represents the WholeBrain or WM

			% Skip PVC for certain ROI and mask combination as the result might not be meaningful
			bSkipPVC = 0;

            % pvPrimary is the main tissue type that is investigated
            % pvSecondary is the other tissue type that is used with PVC

            %   x.S.TissueMaskingLocal - value specifying which subject-wise tissue type we will mask with. Cannot be a vector
            %                        (loop outside this function for multiple tissue types)
			% 'GM' = gray matter
            % 'WM' = white matter
			% 'CSF' = cerebrospinal fluid
            % 'GM+WM' = whole brain parenchyma GM+WM, previously was 'WB', alternatively can be defined as 'WM+GM'
			% 'GM+CSF' = GM+CSF combination, 'CSF+GM' does the same
			% 'WM+CSF' = WM+CSF combination
			% 'GM+WM+CSF' = GM+WM+CSF combination

			if ~x.S.IsASL
				pvPrimary = ones(size(Data3DIm)); % no masking
				pvSecondary = [];
				bSkipPVC = 1;
			else
				switch x.S.TissueMaskingLocal
                    case 'GM'
                        % we want GM, so keep tissue masks as they are
				        pvPrimary = pGM;
				        pvSecondary = pWM;						
						pvPrimaryName = 'GM';
						pvSecondaryName = 'WM';
                    case 'WM'
                        % we want WM, so we flip the ROIs, using GM as "WM" in PVC
                        pvPrimary = pWM;
				        pvSecondary = pGM;
						pvPrimaryName = 'WM';
						pvSecondaryName = 'GM';
					case 'CSF'
                        % we want CSF, so GM+WM is used for PVC
                        pvPrimary = pCSF;
				        pvSecondary = pWM+pGM;
						pvPrimaryName = 'CSF';
						pvSecondaryName = 'GM+WM';
					case {'GM+CSF', 'CSF+GM'}
                        % we want GM+CSF, so WM is used for PVC
                        pvPrimary = pGM+pCSF;
				        pvSecondary = pWM;
						pvPrimaryName = 'GM+CSF';
						pvSecondaryName = 'WM';						
					case {'WM+CSF', 'CSF+WM'}
                        % we want WM+CSF, so GM is used for PVC
                        pvPrimary = pWM+pCSF;
				        pvSecondary = pGM;
						pvPrimaryName = 'WM+CSF';
						pvSecondaryName = 'GM';						
                    case {'WB', 'GM+WM', 'WM+GM'}
                        % we want GM+WM, using CSF as "WM" in PVC
						if strcmp(x.S.TissueMaskingLocal, 'WB')
							warning('TissuMasking==WB was used. This options was discontinued and was replaced by GM+WM. TissueMasking==GM+WM is used now, but please modify your input for the next time.')
						end
				        pvPrimary = pGM+pWM;
				        pvSecondary = pCSF; % CSF
						pvPrimaryName = 'GM+WM';
						pvSecondaryName = 'CSF';
					case {'GM+WM+CSF', 'GM+CSF+WM', 'WM+GM+CSF', 'WM+CSF+GM', 'CSF+GM+WM', 'CSF+WM+GM'}
				        pvPrimary = pGM+pWM+pCSF;
				        pvSecondary = []; % empty
						pvPrimaryName = 'GM+WM+CSF';
						pvSecondaryName = 'empty';
				        bSkipPVC = 1;
                    otherwise
                        error('Unknown tissue type chosen, should be one out of ''GM'', ''WM'', ''CSF'' or combinations of those such as ''GM+WM''');
				end
			end

            % Defaulting outputs for ROI visualization
            % We want to have an example visualization for each new ROI, but not the left and right copies
            if strcmpi(namesROIuse{iROI}(end), 'b') % only rerun for b=bilateral ROIs
                pathOutput_sCoV = [];
                pathOutput_CBF = [];
                pathOutput_volume = [];
                pathOutput_nonASL_median = [];
                pathOutput_nonASL_CoV = [];
            end

			if ~x.S.IsASL
				CurrentMaskInclVascular = SubjectSpecificMasks(:,:,:,iROI) & isfinite(Data3DIm);
				if x.S.IsVolume
                    %% Volume
                    % Visualization first
                    

		            fileName = [output_ID_noDate '_ROI' xASL_num2str(iROI) '-' namesROIuse{iROI} '_' x.S.SubjectSessionID{SubjSess,1} '_volume_sum'];
                    [pathOutput_volume] = xASL_stat_VisualizeSubjectWiseROI(x, CurrentMaskInclVascular, Data3DIm, fileName, pathOutput_volume);
                    
					x.S.DAT_sum_PVC0(SubjSess,iROI) = sum(Data3DIm(CurrentMaskInclVascular)) .* prod(VoxelSize);
				else
                    %% Non-ASL median
                    % Visualization first
		            fileName = [output_ID_noDate '_ROI' xASL_num2str(iROI) '-' namesROIuse{iROI} '_' x.S.SubjectSessionID{SubjSess,1} '_nonASL_median'];
                    [pathOutput_nonASL_median] = xASL_stat_VisualizeSubjectWiseROI(x, CurrentMaskInclVascular, Data3DIm, fileName, pathOutput_nonASL_median);

                    [~, ~, ~, ~, x.S.DAT_median_PVC0(SubjSess,iROI)] = xASL_stat_ComputeMean(Data3DIm, CurrentMaskInclVascular, 0, [0 0 0 0 1]);
                    
                    %% Non-ASL CoV
                    % Visualization first
		            fileName = [output_ID_noDate '_ROI' xASL_num2str(iROI) '-' namesROIuse{iROI} '_' x.S.SubjectSessionID{SubjSess,1} '_nonASL_CoV'];
                    [pathOutput_nonASL_CoV] = xASL_stat_VisualizeSubjectWiseROI(x, CurrentMaskInclVascular, Data3DIm, fileName, pathOutput_nonASL_CoV);

					x.S.DAT_CoV_PVC0(SubjSess,iROI) = xASL_stat_ComputeSpatialCoV(Data3DIm, CurrentMaskInclVascular, 0);
				end
            else
                %% A. For ASL stats, first initialize defaults (NaNs)
                % pvPrimary is the main tissue type that is investigated
                % pvSecondary is the other tissue type that is used with PVC

				if ~bMasking(3) % no tissue-masking
                    pvPrimary = ones(size(Data3DIm));
                    pvSecondary = [];
					bSkipPVC = 1;
				end

				% Skip tissue masking for Lesions or ROIs
				if x.S.bSubjectSpecificROI 
					pvPrimary = SubjectSpecificMasks(:,:,:,iROI);
                    					
					if x.S.InputNativeSpace
						bSkipPVC = 0;% Native-space ROIs have sufficient variation within the lesion vs non-lesions to calculate through PVC
						pvSecondary = 1-pvPrimary;
					else
						bSkipPVC = 1;
						pvSecondary = [];
					end
				end


                %% B. Then check for empty data first, in which case we will skip this subject-run
				if ~any(Data3DIm > 0, 'all')
					% Check for empty CBF map first
                    fprintf('%s\n', ['Warning: Empty ' x.S.InputDataStr ' image for ' x.SUBJECTS{iSubject} '_ASL_' xASL_num2str(iSess)]);
				else
                    %% C. In the case of existing data, we start with images without vascular masking (InclVascular)
                
				    % Apply tissue-masking (which is de facto turned off for Lesions, because the masks are volumes completely filled with ones)
				    CurrentMaskInclVascular = SubjectSpecificMasks(:,:,:,iROI)>0.1 & pvPrimary>x.S.TissueThresholdLocal;
    
				    % Apply susceptibility mask
					if bMasking(1)
                        CurrentMaskInclVascular = CurrentMaskInclVascular & SusceptibilityMask;
					end

					% Now check for empty masks
					if ~any(CurrentMaskInclVascular > 0, 'all')
						fprintf('%s\n', ['* Empty ' x.S.TissueMaskingLocal ' ' x.S.InputDataStr ' mask for ' x.SUBJECTS{iSubject} '_ASL_' xASL_num2str(iSess) ', ROI ' xASL_num2str(iROI) ':' namesROIuse{iROI}]);
					elseif ~any(pvPrimary > 0, 'all')
						fprintf('%s\n', ['* Empty pv' pvPrimaryName ' for ' x.SUBJECTS{iSubject} '_ASL_' xASL_num2str(iSess) ', ROI ' xASL_num2str(iROI) ':' namesROIuse{iROI}]);
					elseif ~isempty(pvSecondary) && ~any(pvSecondary > 0, 'all')
						fprintf('%s\n', ['* Empty pv' pvSecondaryName ' for ' x.SUBJECTS{iSubject} '_ASL_' xASL_num2str(iSess) ', ROI ' xASL_num2str(iROI) ':' namesROIuse{iROI}]);
					else
						% Check if the ROI size is large enough
                        
						maskValid = (CurrentMaskInclVascular>0) & isfinite(Data3DIm) & (Data3DIm~=0);
                        maskSize = sum(maskValid, 'all');
                        maskVolume = maskSize .* prod(VoxelSize) ./ 1000;
                        x.S.DAT_VolumeROI_CoV(SubjSess,iROI) = maskVolume;

                        x.S.DAT_CNR_CoV(SubjSess,iROI) = xASL_stat_GetROIstatistics_CalculateCNR(maskValid, pvPrimary, pvSecondary, Data3DIm);

						if maskSize < MinVoxels
							fprintf('%s\n', [x.S.InputDataStr ' ' x.S.TissueMaskingLocal ' Thrsh' num2str(x.S.TissueThresholdLocal) ' CoV ' namesROIuse{iROI} ' ' x.S.SubjectSessionID{SubjSess,1} ' has only ' xASL_num2str(maskVolume) ' mL, ROI may not be reliable']);
                        end

                        if maskSize>0

						    %% CoV
						    % Visualization first
						    fileName = [output_ID_noDate '_ROI' xASL_num2str(iROI) '-' namesROIuse{iROI} '_' x.S.SubjectSessionID{SubjSess,1} '_sCoV'];
						    [pathOutput_sCoV] = xASL_stat_VisualizeSubjectWiseROI(x, CurrentMaskInclVascular, Data3DIm, fileName, pathOutput_sCoV);
    
						    if bSkipPVC
							    x.S.DAT_CoV_PVC0(SubjSess,iROI) = xASL_stat_ComputeSpatialCoV(Data3DIm, CurrentMaskInclVascular, [], 0);
						    else
							    % No visualization here, because there is no different masking
							    [x.S.DAT_CoV_PVC0(SubjSess,iROI), x.S.DAT_CoV_PVC2(SubjSess,iROI)] = xASL_stat_ComputeSpatialCoV(Data3DIm, CurrentMaskInclVascular, [], [1, 1], pvPrimary, pvSecondary); % PVC==2, "dual-compartment" (full) PVC (regress pGM & pWM)
						    end
                        end

						%% D. Now we take the mean etc, after removing vascular masks (ExclVasculara)
						if bMasking(2)==1 % apply vascular mask, but rename this to CurrentVascular mask, because we still need the original CurrentMaskNotVascular for 4D temporal calculations
							CurrentMaskExclVascular = CurrentMaskInclVascular & VascularMask;
						else
							% Otherwise keep CurrentMaskNotVascular as is, don't apply a vascular mask
							CurrentMaskExclVascular = CurrentMaskInclVascular;
						end

						% Visualization first (this differs from sCoV only by the vascular mask)
						fileName = [output_ID_noDate '_ROI' xASL_num2str(iROI) '-' namesROIuse{iROI} '_' x.S.SubjectSessionID{SubjSess,1} '_CBF'];
						[pathOutput_CBF] = xASL_stat_VisualizeSubjectWiseROI(x, CurrentMaskExclVascular, Data3DIm, fileName, pathOutput_CBF);

						% Check if the ROI size is large enough
						maskValid = (CurrentMaskExclVascular>0) & isfinite(Data3DIm) & (Data3DIm~=0);
                        maskSize = sum(maskValid, 'all');
                        maskVolume = maskSize .* prod(VoxelSize) ./ 1000;
                        x.S.DAT_VolumeROI_Mean(SubjSess,iROI) = maskVolume;

                        x.S.DAT_CNR_Mean(SubjSess,iROI) = xASL_stat_GetROIstatistics_CalculateCNR(maskValid, pvPrimary, pvSecondary, Data3DIm);

						if maskSize < MinVoxels
                            fprintf('%s\n', [x.S.InputDataStr ' ' x.S.TissueMaskingLocal ' Thrsh' num2str(x.S.TissueThresholdLocal) ' Mean ' namesROIuse{iROI} ' ' x.S.SubjectSessionID{SubjSess,1} ' has only ' xASL_num2str(maskVolume) ' mL, ROI may not be reliable']);
                        end

						% In a single function, we calculate PVC0, PVC1, PVC2, and median
                        if maskSize>0
						    if ~bSkipPVC
							    [x.S.DAT_mean_PVC0(SubjSess,iROI), x.S.DAT_mean_PVC1(SubjSess,iROI), x.S.DAT_mean_PVC2(SubjSess,iROI), ~, x.S.DAT_median_PVC0(SubjSess,iROI)] = ...
								    xASL_stat_ComputeMean(Data3DIm, CurrentMaskExclVascular, [], [1 1 1 1 1], pvPrimary, pvSecondary);
						    else
							    [x.S.DAT_mean_PVC0(SubjSess,iROI), x.S.DAT_mean_PVC1(SubjSess,iROI), ~, ~, x.S.DAT_median_PVC0(SubjSess,iROI)] = ...
								    xASL_stat_ComputeMean(Data3DIm, CurrentMaskExclVascular, [], [1 1 0 0 1], pvPrimary, pvSecondary);
                            end
                        end
					end

					%% Diff_CoV, new parameter by Jan Petr
					% x.S.DAT_Diff_CoV_PVC0(SubjSess,iROI) = xASL_stat_ComputeDifferCoV(Data3DIm, CurrentMaskNotVascular, [], 0);
					% if ~bSkipPVC
					% x.S.DAT_Diff_CoV_PVC1(SubjSess,iROI) = xASL_stat_ComputeDifferCoV(Data3DIm, CurrentMaskNotVascular, [], 1, pvPrimary, [], 0);
					% x.S.DAT_Diff_CoV_PVC2(SubjSess,iROI) = xASL_stat_ComputeDifferCoV(Data3DIm, CurrentMaskNotVascular, [], 2, pvPrimary, pvSecondary, 0);
					% end
					%% 4D temporal data calculations - do not always exist
					if ~isempty(Data4DIm)
					    % Initialize the precalculated vectors
					    sCoV4D = zeros(1, size(Data4DIm, 4));
					    diffCoV4D = zeros(1, size(Data4DIm, 4));
    
					    % Precalculate the temporal values - use functions that work in 3D only to do it for each temporal point
					    for iRepetition=1:size(Data4DIm, 4)
						    sCoV4D(iRepetition) = xASL_stat_ComputeSpatialCoV(Data4DIm(:,:,:, iRepetition), CurrentMaskInclVascular);
					    end
    
					    for iRepetition=1:size(Data4DIm, 4)
						    diffCoV4D(iRepetition) = xASL_stat_ComputeDifferCoV(Data4DIm(:, :, :, iRepetition), CurrentMaskInclVascular);
					    end
					    
					    % Compute the temporal values - we add here the type of statistics and PVC status, the contrast type (CBF/ATT/Tex) is assigned outside of this function
					    % We already do all the averaging here, so it has to be contained in the name
					    x.S.DAT_CoV4D_mean_PVC0(SubjSess, iROI) = mean(sCoV4D, 'omitnan');
					    x.S.DAT_CoV4D_sd_PVC0(SubjSess, iROI) = std(sCoV4D, [], 'omitnan');
					    x.S.DAT_diffCoV4D_mean_PVC0(SubjSess, iROI) = mean(diffCoV4D, 'omitnan');
					    x.S.DAT_diffCoV4D_sd_PVC0(SubjSess, iROI) = std(diffCoV4D, [], 'omitnan');
    
                        % Compute average label position stats
                        % Initialization
					    mean4D_SliceWise = zeros(size(Data4DIm, 3), size(Data4DIm, 4));
                        sCoV4D_SliceWise = zeros(size(Data4DIm, 3), size(Data4DIm, 4));
                        tempSD4D_SliceWise = zeros(1, size(Data4DIm, 3));
    
					    %diffCoV4DCenter = zeros(1, size(Data4DIm, 2));
					    % Precalculate the temporal values in 2D for each slice and repetition
					    for iSlice=1:size(Data4DIm, 3)
						    for iRepetition=1:size(Data4DIm, 4)
							    mean4D_SliceWise(iSlice, iRepetition) = xASL_stat_ComputeMean(Data4DIm(:, :, iSlice, iRepetition), CurrentMaskInclVascular(:, :, iSlice), 0);
							    sCoV4D_SliceWise(iSlice, iRepetition) = xASL_stat_ComputeSpatialCoV(Data4DIm(:, :, iSlice, iRepetition), CurrentMaskInclVascular(:, :, iSlice), 0);
						    end
						    % First STD across repetitions, the slice-wise mean
						    tempSD4D_SliceWise(iSlice) = xASL_stat_ComputeMean(std(Data4DIm(:, :, iSlice, :), [], 4, 'omitnan'), CurrentMaskInclVascular(:, :, iSlice), 0);
					    end
    
					    % For each repetition - calculate the best slice
					    vectorSlice = repmat((1:size(Data4DIm, 3))', [1 size(mean4D_SliceWise, 2)]); % Vector with slice numbers
					    mean4D_SliceWise = abs(mean4D_SliceWise); % flip negative values
						mean4DcenterSlice = sum(mean4D_SliceWise.*vectorSlice, 1, 'omitnan')./sum(mean4D_SliceWise, 1, 'omitnan'); % Calculate the weighted mean
						x.S.DAT_LabelSliceLocation4D_tMean_PVC0(SubjSess, iROI) = mean(mean4DcenterSlice, 'omitnan');
					    x.S.DAT_LabelSliceLocation4D_tSD_PVC0(SubjSess, iROI) = std(mean4DcenterSlice, [], 'omitnan');
    
					    sCoV4D_SliceWise = abs(sCoV4D_SliceWise); % flip negative values
                        % Note that sCoV4D is only negative for negative means
						sCoV4DcenterSlice = sum(sCoV4D_SliceWise.*vectorSlice, 1, 'omitnan')./sum(sCoV4D_SliceWise, 1, 'omitnan'); % Calculate the weighted mean
					    x.S.DAT_LabelsCoV_SliceLocation_tSD_PVC0(SubjSess, iROI) = std(sCoV4DcenterSlice, [], 'omitnan');
    
						x.S.DAT_SlicetSD_SliceLocation_PVC0(SubjSess, iROI) = sum(tempSD4D_SliceWise.*vectorSlice(:,1)', 'omitnan')./sum(tempSD4D_SliceWise, 'omitnan'); % Calculate the weighted mean
					end % if ~isempty(Data4DIm)
				end % if ~xASL_stat_SumNan(Data3DIm(:))
			end % x.S.IsASL
		end % for iROI=1:size(SubjectSpecificMasks,2)
        
        % Create last rows if missing
		FieldsAre = {'DAT_mean_PVC0' 'DAT_median_PVC0' 'DAT_mean_PVC2' 'DAT_mean_PVC2' 'DAT_CoV_PVC2' 'DAT_CoV4D_mean_PVC0' 'DAT_CoV4D_sd_PVC0' 'DAT_diffCoV4D_mean_PVC0' 'DAT_diffCoV4D_sd_PVC0' 'DAT_VolumeROI_CoV' 'DAT_VolumeROI_Mean' 'DAT_CNR_CoV' 'DAT_CNR_Mean'};
        for iField = 1:length(FieldsAre)
            if isfield(x.S, FieldsAre{iField})
				% Go through all the missing rows
				for iRow = (size(x.S.(FieldsAre{iField}),1)+1):TotalRows
					x.S.(FieldsAre{iField})(iRow, 1:end) = NaN;
				end
            end
        end
        
	end % for iSess=1:nSessions
end % for iSub=1:x.dataset.nSubjects

%% 5. Housekeeping
x.S.NamesROI = namesROIuse;
fprintf('\n');

end



%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
function [pathOutput] = xASL_stat_VisualizeSubjectWiseROI(x, MaskROI, BackgroundImage, fileName, pathOutput)
%xASL_stat_VisualizeSubjectWiseROI Show ROI projected on image
% IN: MaskROI           = the actual ROI that will be projected
% IN: BackgroundImage   = image that we will project the ROI on (e.g., qCBF image)
% IN: fileName          = filename that we will use for pathOutput, i.e. datatype_ROI_subject_session_unit, e.g., qCBF_StandardSpace_TotalGM_sub-017_1_ASL_1_CBF
%
% OUT: pathOutput       = used to check if we already saved this visualization image
%                         within the same population module run, we want to save this visualization only once with the full bilateral ROI
%                         but xASL_stat_GetROIstatistics iterates each ROI 1 bilateral 2 left- 3 right-sided.
%                         So if we rerun the population module, this will be overwritten, but within the same population module run, this will be
%                         saved once

    if nargin<5 || isempty(pathOutput)
        pathOutput = []; % By default, this is empty, and only will be filled if we actually saved something
    elseif ~isempty(pathOutput) % because we already saved this file, we will skip it now
        return;
    end

	if x.S.SubjectWiseVisualization && ~x.S.InputNativeSpace
		% this takes extra computation time, hence best switched off by default
        [~, pathOutput] = xASL_vis_CreateVisualFig(x, {BackgroundImage, MaskROI}, x.S.CheckMasksDir, [], fileName);
    end

end



%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
function [S] = RemoveSuffixes(S)
%RemoveSuffixes Clean output_ID by removing previous suffixes
%
% FORMAT: [S] = RemoveSuffixes(S)
%
% INPUT:
%   S           - struct containing statistical pipeline environment parameters (REQUIRED)
%
% OUTPUT:
%   S           - same as input
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% DESCRIPTION: This function removes strings from previous output_ID usage,
%              allowing to reuse this field
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% EXAMPLE: S = RemoveSuffixes(S);
% __________________________________

% Define here which strings to remove
StrRemove = {'PVEC0' 'PVEC1' 'PVEC2' 'paired t-test'};

for iStr=1:length(StrRemove)
    INDEXfind = strfind(S.output_ID, StrRemove{iStr} );
    if ~isempty(INDEXfind)
        S.output_ID = [S.output_ID(1:INDEXfind-2) '_' S.output_ID(INDEXfind+length(StrRemove{iStr})+1:end)];
    end
end

UnderScoreFound = strfind(S.output_ID, '_' );
if ~isempty(UnderScoreFound)
    if UnderScoreFound(length(UnderScoreFound))==length(S.output_ID)
        S.output_ID = S.output_ID(1:end-1);
    end
end

end



%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
function [ROI] = xASL_im_CreatePVEcROI(x, ROI, pGM, pWM)
%xASL_im_CreatePVEcROI Runs ROI expansion for PVC, but does that for GM only
%
% FORMAT: [ROI] = xASL_im_CreatePVEcROI(x, ROI, pGM, pWM)
%
% INPUT:
%   x     - struct containing pipeline environment parameters (REQUIRED)
%   ROI   - ROI that we wish to expand (REQUIRED)
%   pGM   - GM probability map (this should be in ASL resolution) (REQUIRED)
%   pWM   - WM probability map (this should be in ASL resolution) (REQUIRED)
% OUTPUT:
%   ROI   - same as input
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% DESCRIPTION: This function runs the ROI expansion for PVC, to ensure that
%              there is sufficient pWM inside the ROI for PVC

%              We also remove pCSF from the mask
%              For a ROI that originated from the GM, voxels that contain CSF are shared with GM only.
%              By excluding pCSF>35% we improve PVEc
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% EXAMPLE: [ROI] = xASL_im_CreatePVEcROI(x, ROI, pGM, pWM);
% __________________________________

ROI = (ROI>0) & x.S.masks.WBmask;

if x.S.InputNativeSpace
	% native space
	ROI = xASL_im_PVC_ROIexpansion(ROI, pGM, pWM, 2); % Dilate ROI
else
	% standard space
	ROI = xASL_im_PVC_ROIexpansion(ROI, pGM, pWM, 5); % Dilate ROI
end
	
%pCSF = max(0,1-pGM-pWM);
%ROI(pCSF>0.35) = 0; % Remove pCSF from the mask
%ROI = xASL_im_PVC_ROIexpansion(ROI, pGM, pWM, 17); % Dilate ROI

end



%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
function [ROI] = xASL_im_PVC_ROIexpansion(ROI, pGM, pWM, WMdistMax)
%xASL_im_PVC_ROIexpansion Dilate a GM ROI inwards to include sufficient WM for PVC
%
% FORMAT: [ROI] = xASL_im_PVC_ROIexpansion(ROI, pGM, pWM, WMdistMax)
%
% INPUT:
%   ROI       - ROI binary mask that we wish to expand (NB: this should not be a map) (REQUIRED)
%   pGM       - GM probability map (this should be in ASL resolution) (REQUIRED)
%   pWM       - WM probability map (this should be in ASL resolution) (REQUIRED)
%   WMdistMax - maximum added distance from ROI mask that we want to include WM (in nVoxels).
%               When WMdistMax==0, we compute the WMdistMax for
%               each ROI mask separately (OPTIONAL, DEFAULT=0)
%
% OUTPUT:
%   ROI       - same as input
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% DESCRIPTION: This function expands a GM ROI mask to include sufficient WM for
%              robust PVC. The rationale is that we often want to obtain GM CBF
%              for which we define an GM ROI, but we need to be sure that
%              this ROI contains sufficient WM content for PVC to work:
%              a) we create GM+CSF masks inside and outside the ROI mask
%              b) for both we compute the distance transform, i.e. a map
%                 stating for each voxel what its distance to the ROI mask is
%              c) Here we dilate the ROI mask until we reach threshold
%                 WMdistMax: i.e. certain nVoxels distance from the ROI mask
%                 We have two options: either 1) predefine the WMdistMax
%                 OR 2) compute the WMdistMax for each ROI separately.
%                 Both options use the same procedure, they only differ in
%                 the stopping criteria. Option 1 is faster and more consistent,
%                 option 2 is perhaps more fair/accurate. Both are
%                 arbitrary/pragmatic solutions.
%
%                 1) dilate ROI mask until we reach threshold WMdistMax
%                 2) dilate ROI mask until we reach the following:
%                    within the ROI:
%                    WM size > 0.5 GM size OR WM > 0.25 GM size & pWM > pGM
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% EXAMPLE: ROI = xASL_im_PVC_ROIexpansion(ROI, pGM, pWM, 17);
% __________________________________

%% Admin
GMmask = pGM>0.7;
WMmask = pWM>0.8;

Iteration = 1;
MaxIt = 100;

nVoxelsGMROI = sum(GMmask(ROI), 'all');
nVoxelsWMROI = sum(WMmask(ROI), 'all');
pGMROIsum = sum(pGM(ROI), 'all');
pWMROIsum = sum(pWM(ROI), 'all');

if  ~any(ROI>0, 'all')
    fprintf('%s','Empty ROI, skipping PVEc expansion');
    return;
end

%% a) Create binary GM masks inside/outside ROI
% Take the GM+CSF that is IN and OUT of the ROI
imMaskIN = ROI.*(1-pWM);
imMaskOUT = (1-ROI).*(1-pWM);

% Calculate median GM value in the ROI per slice
 for iSlice = 1:size(ROI,3)
     GMslice = pGM(:,:,iSlice);
     ROIslice = ROI(:,:,iSlice);
     GMvoxels = GMslice(ROIslice);
     GMvoxels = GMvoxels(GMvoxels>0.1);

     if ~isempty(GMvoxels) % Use median GM inside ROI for thresholding the ROIs
         GMmedian = sort(GMvoxels);
         GMmedian = GMmedian(ceil(length(GMmedian)*0.3));
         imMaskIN(:,:,iSlice)  = imMaskIN(:,:,iSlice) > GMmedian;
         imMaskOUT(:,:,iSlice) = imMaskOUT(:,:,iSlice) > GMmedian;
     else % Else threshold by 0.1
         imMaskIN(:,:,iSlice)  = imMaskIN(:,:,iSlice) > 0.1;
         imMaskOUT(:,:,iSlice) = imMaskOUT(:,:,iSlice) > 0.1;
     end
 end

%% b) Compute distance transform
% Now that we have binary masks of GM inside and outside the ROI
% We calculate the distance transform from both
maskINdist = xASL_im_DistanceTransform(imMaskIN);
maskOUTdist = xASL_im_DistanceTransform(imMaskOUT);

%% c) Add WM layers until we reach desired ratio of GM/WM content
if WMdistMax>0 % Add all reasonable WM voxels within the specified maximum distance

    maskAdd = (maskINdist <= WMdistMax); % Find voxels that are distance within the WMdistMax close to the GMmask
    maskAdd = maskAdd .* (maskINdist < maskOUTdist); % If they are not closer to the non-ROI GM
    maskAdd = maskAdd .* (1-ROI); % and if they are not in the ROI yet
    maskAdd = maskAdd .* (pWM > 0.1); % Check if they have WM voxels inside
    ROI = ROI + maskAdd; % Then add them

else % It adds layers of WM until reaching certain ratio of GM and WM size (nVoxels)/content(p) within ROI:
     % size WM/GM > 0.5 OR size WM/GM > 0.25 & content WM>GM

    while Iteration<MaxIt && nVoxelsGMROI>(2*nVoxelsWMROI) && ~(nVoxelsGMROI<(4*nVoxelsWMROI) && pGMROIsum<pWMROIsum)
        % Only add voxels that are closer to the ROI or the GM part of the ROI than they are to surrounding GM structures outside the ROI

        maskAdd = (maskINdist > (Iteration-1)) .* (maskINdist <= Iteration); % Find voxels that are distance Iteration close to the GMmask
        maskAdd = maskAdd .* (maskINdist < maskOUTdist); % If they are not closer to the non-ROI GM
        maskAdd = maskAdd .* (1-ROI); % and if they are not in the ROI yet
        maskAdd = maskAdd .* (pWM > 0.1); % Check if they have WM voxels inside
        ROI = ROI + maskAdd; % Then add them

		ROI = logical(ROI);
        % Recalculate the sums
        nVoxelsGMROI = sum(GMmask(ROI), 'all');
        nVoxelsWMROI = sum(WMmask(ROI), 'all');
        pGMROIsum = sum(pGM(ROI), 'all');
        pWMROIsum = sum(pWM(ROI), 'all');

        Iteration = Iteration+1;
    end
end

end


%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
%% ------------------------------------------------------------------------------------------------------------
function [roiCNR] =  xASL_stat_GetROIstatistics_CalculateCNR(maskIn, pvPrimary, pvSecondary, DataIn)
%xASL_stat_GetROIstatistics_CalculateCNR Calculates CNR as QC criterion
%
% FORMAT: [roiCNR] =  xASL_stat_GetROIstatistics_CalculateCNR(maskIn, pvPrimary, pvSecondary, DataIn)
%
% INPUT:
%   maskIn          - ROI binary mask (REQUIRED)
%   pvPrimary       - e.g., GM probability map (this should be in ASL resolution) (REQUIRED)
%   pvSecondary     - e.g., WM probability map (this should be in ASL resolution) (REQUIRED)
%   DataIn          - ASL input data (REQUIRED)
%
% OUTPUT:
%   roiCNR          - contrast-to-noise
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% DESCRIPTION: 
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% EXAMPLE: [roiCNR] =  xASL_stat_GetROIstatistics_CalculateCNR(ROI, pGM, pWM, im);
% __________________________________

    roiCNR = NaN;

    % Basic parameter check - two equal ROIs need to be provided
	if isempty(pvPrimary) || isempty(pvSecondary) || ~isequal(size(pvPrimary), size(pvSecondary))
		% Output NaN, but do not report an error as calling this function without secondary PV is common
		return;
	end
    % Get CNR of this ROI
    % First select equally amount of voxels from primary and secondary tissue types
    indicesAre = find(maskIn);
    
    % Higher score = relatively more primary tissue
    pvScore = pvPrimary(indicesAre) ./ (pvPrimary(indicesAre)+pvSecondary(indicesAre));
    [~, pvOrder] = sort(pvScore, 'descend');
    nSelect = floor(numel(indicesAre)/2);

    % Define masks
    maskPrimary = false(size(maskIn));
    maskSecondary = false(size(maskIn));
    maskPrimary(indicesAre(pvOrder(1:nSelect))) = true;
    maskSecondary(indicesAre(pvOrder(end-nSelect+1:end))) = true;

    roiPrimaryMean = mean(DataIn(maskPrimary), 'all', 'omitnan');
    roiSecondaryMean = mean(DataIn(maskSecondary), 'all', 'omitnan');

    roiPrimarySD = std(DataIn(maskPrimary), [], 'all', 'omitnan');
    roiSecondarySD = std(DataIn(maskSecondary), [], 'all', 'omitnan');
    roiSDsqrt = sqrt(0.5*(roiPrimarySD^2+roiSecondarySD^2));
    roiCNR = (roiPrimaryMean - roiSecondaryMean) / roiSDsqrt;

end