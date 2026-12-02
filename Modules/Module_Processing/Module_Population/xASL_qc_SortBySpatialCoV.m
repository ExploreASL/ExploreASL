function xASL_qc_SortBySpatialCoV(x, Threshold1, Threshold2)
%xASL_wrp_GetROIstatistics Compute statistics for each ROI
%
% FORMAT: xASL_qc_SortBySpatialCoV(x, Threshold1, Threshold2)
% 
% INPUT:
%   x                            - struct containing statistical pipeline environment parameters (REQUIRED)
%   Threshold1 & Threshold2      - spatial CoV thresholds that are used to bin the ASL images per:
%                                  CBF contrast < Threshold1 < vascular contrast < Threshold2 < artifactual contrast
%                                  (OPTIONAL, DEFAULT -> Threshold1 = 0.67; Thresholds2 = 1)
%
% OUTPUT: n/a
% -------------------------------------------------------------------------------------------------------------------------
% DESCRIPTION: This function organizes the ASL QC images in //analysis/Population/ASLCheck
%              into CBF, vascular and artifactual contrast per the
%              spatial CoV thresholds defined above, in folders:
%              //analysis/Population/ASLCheck/1_CBFContrast
%              //analysis/Population/ASLCheck/2_VascularContrast
%              //analysis/Population/ASLCheck/3_ArtifactualContrast
% 			   Invalid spatial CoV numbers (e.g. NaN) will go to:
% 			   //analysis/Population/ASLCheck/4_Unknown_sCoV
%              Note: these outputs need to be visually checked; but
%              pre-sorting them by spatial CoV puts them already in
%              categories that are quick to skim through and manually
%              correct by moving the images
%
%              The idea is then that only category 1 images are used
%              for perfusion (CBF) analyses, both categories 1 & 2 for the
%              vascular (sCoV) analyses, and the category 3 images excluded
%              from analysis.
%
%              PM: this code does not include multiple sessions per subject yet!
% 			   NB: this code uses the //analysis/Population/Stats/CoV_qCBF*TotalGM*.csv file,
% 				   make sure that this file isn't edited! 
% -------------------------------------------------------------------------------------------------------------------------
% EXAMPLE: xASL_qc_SortBySpatialCoV(x);
% __________________________________
% SPDX-License-Identifier: Apache-2.0
% ExploreASL; see permissions and limitations at https://github.com/ExploreASL/ExploreASL/blob/main/LICENSE
% __________________________________



%% Admin
if nargin<2 || isempty(Threshold1)
    Threshold1 = 0.67;
end
if nargin<3 || isempty(Threshold2)
    Threshold2 = 1;
end

%% Find spatial CoV stats
FileList = xASL_adm_GetFileList(x.S.StatsDir, ['(?i)^CoV_qCBF_GM-Thrsh0\.\d+_Space-Standard_Total_n-' num2str(x.dataset.nSubjects) '_.*PVC-0\.tsv$'], 'List',[0 Inf]);

if isempty(FileList)
    warning('Couldnt find spatial CoV information! File missing, skipping...');
    return;
end

%% Select the most recent version
for iFile=1:length(FileList)
    filethreshold{iFile} = regexp(FileList{iFile}, 'Thrsh(\d+\.\d)', 'tokens', 'once');
    isPreferredThreshold(iFile) = str2double(filethreshold{iFile}) == 0.5;
    
    dateToken = regexp(FileList{iFile}, '_n-\d+_(\d{2}[A-Za-z]{3}\d{4})_PVC-\d+(?:\.tsv)?$', 'tokens', 'once');
    try
        fileDates(iFile) = datetime(dateToken{1}, 'InputFormat', 'ddMMMyyyy', 'Locale', 'en_US');
    catch
        warning(['Invalid date in filename: ' FileList{iFile}]);
    end
end

validIndices = find(~ismissing(fileDates)); % Exclude filenames without a valid date
if isempty(validIndices)
    warning('No spatial CoV TSV files with valid filename dates found.');
    return;
end

if any(validIndices(:) & isPreferredThreshold(:))
    % otherwise, if there is no preferred threshold (0.5), then we keep using the files we have
    validIndices = find(validIndices & isPreferredThreshold);
end

[~, iLatest] = max(fileDates(validIndices));
PathTSV = fullfile(x.S.StatsDir, FileList{validIndices(iLatest)});

%% Get sCoV sorting from the TSV file
[~, CellTSV] = xASL_bids_csv2tsvReadWrite(PathTSV);
subjectList = CellTSV(3:end,1);

% If the subjectlist doesn't have sessions mentioned, we include them
if isempty(regexpi(subjectList{1}, 'ASL_\d+'))
    indexSession = find(strcmpi(CellTSV(1,:),'session'));
    if ~isempty(indexSession)
        sessionList = CellTSV(3:end,indexSession);
        subjectSessionList = strcat(subjectList,'_',sessionList);
    else
        subjectSessionList = subjectList;
        warning('Could not concatenate subjectlist and session list, this might go wrong');
    end
else
    subjectSessionList = subjectList;
end

columnHeaders = CellTSV(1,:);

if ~strcmp(CellTSV{1,end-2}, 'Total_GM_B')
    warning('Spatial CoV column not found, spatial CoV sorting may go wrong');
end

sCoVList = CellTSV(3:end,end-2);

DirCBF = fullfile(x.D.ASLCheckDir, '1_CBFContrast');
DirVasc = fullfile(x.D.ASLCheckDir, '2_VascularContrast');
DirArti = fullfile(x.D.ASLCheckDir, '3_ArtifactContrast');
DirUnknown_sCoV = fullfile(x.D.ASLCheckDir, '4_Unknown_sCoV');

xASL_delete(DirCBF, true);
xASL_delete(DirVasc, true);
xASL_delete(DirArti, true);
xASL_delete(DirUnknown_sCoV, true);

%% Move the images
fprintf('Sorting ASLCheck QC images for spatial CoV:   ');

% we want these warnings issued only once
% printing multiple lines is fine, but a series of warnings is annoying/too verbose)
bWarningIsEmptyJPG = true;
bWarningIsEmptyIndex = true;

for iSubject=1:x.dataset.nSubjects
    for iSession=1:x.dataset.nSessions
        iSubjSess = (iSubject-1)*x.dataset.nSessions+iSession;
        NameSubjSess = [x.SUBJECTS{iSubject} '_' x.SESSIONS{iSession}];
        xASL_TrackProgress(iSubjSess, x.dataset.nSubjects * x.dataset.nSessions);
    
        % find current JPG
        JPGList = xASL_adm_GetFileList(x.D.ASLCheckDir, ['(?i)^Tra_qCBF_' NameSubjSess '.*'],'List', [0 Inf]);
        % find current sCoV
        Index = find(cellfun(@(y) strcmp(y, NameSubjSess), subjectSessionList));
        
        if isempty(JPGList) % if we did not find an ASL jpg image, skip this subject-session
            fprintf('\n');
            
            if bWarningIsEmptyJPG % Check that we only issue this warning once
                warning(['Missing transversal ASL jpg image in ' x.D.ASLCheckDir ' and possibly others']);
                bWarningIsEmptyJPG = false;
            end

            fprintf('%s\n', ['Did something go wrong in the ASL module for ' NameSubjSess '?   ']);
        else
            if isempty(Index) % if we cannot determine the sCoV, copy this subject-session to 4_Unknown_sCoV
                fprintf('\n');
                
                if bWarningIsEmptyIndex % Check that we only issue this warning once                
                    warning(['Missing sCoV value in ' PathTSV ' and possibly others']);
                    bWarningIsEmptyIndex = false;
                end

                fprintf('%s\n\n', ['Did something go wrong in the ASL module for ' NameSubjSess '?']);
                Ddir = DirUnknown_sCoV;
            else
                sCoV = xASL_str2num(sCoVList{Index});

                % find folder
                if ~isfinite(sCoV) || ~isnumeric(sCoV) || sCoV<=0
                    % for illegal sCoV, 4_Unknown_sCoV
                    Ddir = DirUnknown_sCoV;
                elseif sCoV<Threshold1
                    % for relatively low sCoV, 1_CBFContrast
                    Ddir = DirCBF;
                elseif sCoV<Threshold2
                    % for intermediate sCoV, 2_VascularContrast
                    Ddir = DirVasc;
                else % for high sCoV, 3_ArtifactContrast
                    Ddir = DirArti;
                end
            end
    
            % copy files
            for iJPG=1:length(JPGList)
                OriFile = fullfile(x.D.ASLCheckDir, JPGList{iJPG});
                DestFile = fullfile(Ddir, JPGList{iJPG});
                xASL_adm_CreateDir(Ddir);
                xASL_Copy(OriFile, DestFile, true);
            end
        end
    end
end
fprintf('\n');

end
    