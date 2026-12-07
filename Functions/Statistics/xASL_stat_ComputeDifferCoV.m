function diffCoV = xASL_stat_ComputeDifferCoV(imCBF, imMask, nMinSize, bPVC, imPVprimary, imPVsecondary, b3D)
% Calculates spatial diff coefficient of variation (sCoV) in the image with optional partial volume correction.
%
% FORMAT: diffCoV = xASL_stat_ComputeDifferCoV(imCBF [,imMask, nMinSize, bPVC, imPVprimary, imPVsecondary, b3D])
%
% INPUT:
%   imCBF  - input CBF volume
%   imMask - mask for the calculation (DEFAULT finite part of imCBF)
%   nMinSize    - minimal size of the ROI in voxels, if not big enough, then return NaN (OPTIONAL, DEFAULT 0)
%   bPVC   - perform PV-correction (DEFAULT 0)
%            0 - don't do partial volume correction
%            2 - partial volume correction by using pseudoCov calculated from imPVprimary, imPVsecondary
%   imPVprimary   - GM partial volume map with the same size as imCBF, mandatory for bPVC==2
%   imPVsecondary   - WM partial volume map with the same size as imCBF, mandatory for bPVC==2
%   b3D    - calculate 2D wise or 3D wise (DEFAULT 0)
% OUTPUT:
%   diffCov   - calculated spatial difference coefficient of variation
% -----------------------------------------------------------------------------------------------------------------------------------------------------
% DESCRIPTION: It calculates the spatial DiffCoV value on finite part of imCBF. Optionally a mask IMMASK is provide, 
%              and PVC is done for bPVC==2 using imPVprimary and imPVsecondary masks and constructing
%              pseudoCoV from pseudoCBF image. For bPVC~=2, imPVprimary and imPVsecondary are ignored. It is calculated in 2D or assuming also 3D edges based on B3D.
%              Calculate derivate spatial CoV, by summing up differences in CBF between neighbors.
%              The derivative uses Sobels filter.
%
% EXAMPLE: diffCoV = xASL_stat_ComputeDifferCoV(imCBF)
%          diffCoV = xASL_stat_ComputeDifferCoV(imCBF,imMask)
%          diffCoV = xASL_stat_ComputeDifferCoV(imCBF,[],0,0)
%          diffCoV = xASL_stat_ComputeDifferCoV(imCBF,imMask,[],2,imPVprimary,imPVsecondary)
%          diffCoV = xASL_stat_ComputeDifferCoV(imCBF,imMask,[],2,imPVprimary,imPVsecondary,1)
%          diffCoV = xASL_stat_ComputeDifferCoV(imCBF,[],0,0,[],[],1)
% -----------------------------------------------------------------------------------------------------------------------------------------------------
%
% __________________________________
% SPDX-License-Identifier: Apache-2.0
% ExploreASL; see permissions and limitations at https://github.com/ExploreASL/ExploreASL/blob/main/LICENSE
% __________________________________

%
% 2017-00-00 JP

% Admin
if nargin < 2 || isempty(imMask)
	imMask = ones(size(imCBF));
end

if nargin < 3 || isempty(nMinSize)
	nMinSize = 0;
end

if nargin < 4 || isempty(bPVC)
	bPVC = 0;
end

if nargin < 5
	imPVprimary = [];
end

if nargin < 6
	imPVsecondary = [];
end

if nargin < 7 || isempty(b3D)
	b3D = 0;
end

if sum(imMask, 'all') < nMinSize 
    diffCoV  = NaN;
    return;
end

if bPVC == 0 && (~isempty(imPVprimary) || ~isempty(imPVsecondary))
	error('xASL_stat_ComputeDifferCoV: imPVprimary and imPVsecondary should not be provided for bPVC==0.');
end

if bPVC == 1
	if isempty(imPVprimary)
		error('xASL_stat_ComputeDifferCoV: imPVprimary needs to be provided for bPVC==1.');
	elseif ~isempty(imPVsecondary)
		error('xASL_stat_ComputeDifferCoV: imPVsecondary should not be provided for bPVC==1.');
	end
end

if bPVC == 2
	if isempty(imPVprimary)
		error('xASL_stat_ComputeDifferCoV: imPVprimary needs to be provided for bPVC==2.');
	elseif isempty(imPVsecondary) % For empty imPVsecondary, we return NaN
		diffCoV  = NaN;
		return;
	end
	% If running PVC, then need imPVprimary and imPVsecondary of the same size as imCBF
	if (~isequal(size(imCBF),size(imPVprimary))) || (~isequal(size(imCBF),size(imPVsecondary)))
		error('xASL_stat_ComputeDifferCoV: When running PVC, need imPVprimary and imPVsecondary of the same size as imCBF');
	end
end

% Initialize the filters
sobelFilter     = [-1 -2 -1;0 0 0; 1 2 1];
averageFilter   = [1 1 1; 1 1 1; 1 1 1];
tempEdge        = zeros(size(imCBF),'single');
tempAverage     = zeros(size(imCBF),'single');

% Calculate the pseudoCoV as well for partial volume normalization
if bPVC == 2
	pseudoCoV    = zeros(size(imCBF),'single');
	imPseudoCBF  = imPVprimary + 0.3.*imPVsecondary;
end
    
% Do for all slices and sum for both in-plane directions
for sliceIdx = 1:size(imCBF,3)
	tempEdge(:,:,sliceIdx)      = (conv2(imCBF(:,:,sliceIdx),sobelFilter,'same')/8).^2 + (conv2(imCBF(:,:,sliceIdx),sobelFilter','same')/8).^2;
	tempAverage(:,:,sliceIdx)   = conv2(imCBF(:,:,sliceIdx),averageFilter,'same');
        
	% Calculates the average over the same mask to make sure that only reasonable values
	% are taken and no nans from outside are used
        
	if  bPVC==2
		pseudoCoV(:,:,sliceIdx) = (conv2(imPseudoCBF(:,:,sliceIdx),sobelFilter,'same')/8).^2 + (conv2(imPseudoCBF(:,:,sliceIdx),sobelFilter','same')/8).^2;
		tempAverage(:,:,sliceIdx)   = tempAverage(:,:,sliceIdx) + conv2(imPseudoCBF(:,:,sliceIdx),averageFilter,'same');
	end
end
    
if b3D
	% Do the same for the coronal and sagittal slices
	for sliceIdx = 1:size(imCBF,2)
		sliceData = squeeze(imCBF(:,sliceIdx,:));
		tempEdge(:,sliceIdx,:)      = tempEdge(:,sliceIdx,:) + (conv2(sliceData,sobelFilter,'same')/8).^2 + (conv2(sliceData,sobelFilter','same')/8).^2;
		tempAverage(:,sliceIdx,:)   = tempAverage(:,sliceIdx,:) + conv2(sliceData,averageFilter,'same');
            
		if bPVC == 2
			sliceData = squeeze(imPseudoCBF(:,sliceIdx,:));
			pseudoCoV(:,sliceIdx,:) = pseudoCoV(:,sliceIdx,:) + (conv2(sliceData,sobelFilter,'same')/8).^2 + (conv2(sliceData,sobelFilter','same')/8).^2;
			tempAverage(:,sliceIdx,:)   = tempAverage(:,sliceIdx,:) + conv2(sliceData,averageFilter,'same');
		end
	end
        
	for sliceIdx = 1:size(imCBF,1)
		sliceData = squeeze(imCBF(sliceIdx,:,:));
		tempEdge(sliceIdx,:,:)      = tempEdge(sliceIdx,:,:) + (conv2(sliceData,sobelFilter,'same')/8).^2 + (conv2(sliceData,sobelFilter','same')/8).^2;
		tempAverage(sliceIdx,:,:)   = tempAverage(sliceIdx,:,:) + conv2(sliceData,averageFilter,'same');
		
		if bPVC == 2
			sliceData = squeeze(imPseudoCBF(sliceIdx,:,:));
			pseudoCoV(sliceIdx,:,:) = pseudoCoV(sliceIdx,:,:) + (conv2(sliceData,sobelFilter,'same')/8).^2 + (conv2(sliceData,sobelFilter','same')/8).^2;
			tempAverage(sliceIdx,:,:)   = tempAverage(sliceIdx,:,:) + conv2(sliceData,averageFilter,'same');
		end
	end
end
    
tempEdge = sqrt(tempEdge);
if bPVC == 2
	pseudoCoV = sqrt(pseudoCoV);
end
    
imMask                  = imMask & isfinite(tempAverage);
    
% Calculate a mean of all data and of the derivatives
diffCoV         = mean(tempEdge(imMask)) / mean(imCBF(imMask));

if  bPVC==2
	pseudoCoV       = mean(pseudoCoV(imMask)) / mean(imPseudoCBF(imMask));
	diffCoV     = diffCoV./pseudoCoV;
end
    
end

