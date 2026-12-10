function [Landscape,ParSets,Mu,mubar,SS0A,SF,SM] = ...
    buildBackground(params,tifFile,NF,NM,cellArea)

% ============================================================
% buildBackground
% ============================================================
%
% Builds the spatial background for the Garlick et al. (2014)
% homogenized CWD SIH model.
%
% SPATIAL SCALE
%
%   LANDFIRE raster:       30 m
%   Model grid:           600 m
%   Homogenization scale: 3 km
%
% Therefore:
%
%   600 / 30 = 20
%   3000 / 600 = 5
%
% Processing:
%
%   1. Read 30-m LANDFIRE EVT raster
%   2. Convert LANDFIRE EVT -> Garlick EVT
%   3. Aggregate converted EVT to 600-m cells
%   4. Assign sex-specific motility on the 30-m raster
%   5. Calculate local 3-km harmonic means from 30-m motility
%   6. Aggregate required fields to the 600-m model grid
%   7. Construct Garlick steady-state susceptible populations
%
% IMPORTANT
%
% The LANDFIRE -> Garlick conversion is performed BEFORE
% spatial aggregation. This ensures that multiple LANDFIRE
% classes mapping to the same Garlick class are treated as
% the same habitat before determining the dominant 600-m class.
%
% ============================================================


%% ============================================================
% 1. CHECK INPUTS
% ============================================================

if nargin ~= 5

    error([ ...
        'buildBackground requires exactly 5 inputs:\n' ...
        'buildBackground(params,tifFile,NF,NM,cellArea)' ]);

end


if ~isfile(tifFile)

    error( ...
        'LANDFIRE file not found: %s', ...
        tifFile);

end


%% ============================================================
% 2. SPATIAL RESOLUTION
% ============================================================

landfireResolution = 0.03;       % km = 30 m
modelResolution = 0.60;          % km = 600 m
homogenizationResolution = 3.00; % km = 3000 m


aggregationFactor = ...
    round(modelResolution / landfireResolution);


homogenizationFactor = ...
    round(homogenizationResolution / modelResolution);


if aggregationFactor < 1

    error('Invalid LANDFIRE aggregation factor.');

end


if abs( ...
        aggregationFactor * landfireResolution ...
        - modelResolution) > 1e-10

    error( ...
        'Model resolution must be an integer multiple of LANDFIRE resolution.');

end


if homogenizationFactor < 1

    error('Invalid homogenization factor.');

end


if abs( ...
        homogenizationFactor * modelResolution ...
        - homogenizationResolution) > 1e-10

    error( ...
        'Homogenization resolution must be an integer multiple of model resolution.');

end


fprintf('\n');
fprintf('============================================\n');
fprintf(' BUILDING SPATIAL BACKGROUND\n');
fprintf('============================================\n');

fprintf('\nSpatial resolution:\n');

fprintf('  LANDFIRE:       %.3f km\n', ...
    landfireResolution);

fprintf('  Model:          %.3f km\n', ...
    modelResolution);

fprintf('  Homogenization: %.3f km\n', ...
    homogenizationResolution);

fprintf('  Aggregation:    %d x %d LANDFIRE pixels\n', ...
    aggregationFactor,aggregationFactor);

fprintf('  Homogenization: %d x %d model cells\n', ...
    homogenizationFactor,homogenizationFactor);


%% ============================================================
% 3. READ LANDFIRE RASTER
% ============================================================

fprintf('\nLoading LANDFIRE raster...\n');


% Try the standard reader, then independent TIFF readers if needed.
EVT = readLandfireRaster(tifFile);


if ndims(EVT) ~= 2

    error( ...
        'LANDFIRE raster must be a single-band raster.');

end


EVT = double(EVT);


[nRows,nCols] = size(EVT);


fprintf('  Original raster size: %d x %d\n', ...
    nRows,nCols);


%% ============================================================
% 4. COMPLETE 2025 LANDFIRE -> GARLICK CROSSWALK
% ============================================================
%
% First column:
%       2025 LANDFIRE EVT
%
% Second column:
%       Garlick EVT habitat class
%
% The additional classes at the bottom of this table are the
% classes detected in the user's actual raster that were not
% present in the previous crosswalk.
%
% ============================================================

crosswalk = [

    % ========================================================
    % OPEN / DEVELOPED
    % ========================================================

    7292    11

    7300    21
    7296    22

    7297    23
    7298    23
    7299    23

    7295    31

    7903    21
    7904    21


    % ========================================================
    % BARREN / AGRICULTURE
    % ========================================================

    9001    31
    9016    31
    9018    31
    9009    31

    7754    81
    7755    82

    7963    82
    7965    82
    7966    81
    7967    81
    7968    82


    % ========================================================
    % FOREST / WOODLAND
    % ========================================================

    7011    2011

    7016    2016
    7019    2016
    7059    2016
    7102    2016

    7051    2051

    7045    2052
    7047    2052
    7052    2052

    7054    2054
    7055    2055

    7049    2057
    7061    2061


    % ========================================================
    % SHRUBLANDS
    % ========================================================

    7062    2062
    7250    2062

    7064    2064
    7124    2064

    7066    2066

    7080    2080

    7075    2081
    7081    2081
    7088    2081

    7086    2086

    7093    2093
    9004    2093

    7103    2103
    7107    2107
    7117    2117


    % ========================================================
    % GRASSLAND / STEPPE
    % ========================================================

    7127    2126

    7135    2135
    7153    2153

    7145    2135
    7146    2135


    % ========================================================
    % RIPARIAN / WETLAND
    % ========================================================

    9011    2159
    9019    2159
    9021    2160
    9022    2180

    9327    2159
    9519    2159
    9827    2159


    % ========================================================
    % INTRODUCED / RUDERAL GRASSLAND
    % ========================================================

    9307    2181
    9308    2181
    9309    2181
    9828    2181


    % ========================================================
    % RUDERAL SHRUBLAND
    % ========================================================

    9328    2210
    9336    2210
    7078    2210


    % ========================================================
    % SAGEBRUSH / OTHER SHRUBLAND
    % ========================================================

    7125    2220
    7126    2220


    % ========================================================
    % ADDITIONAL CLASSES FOUND IN THE ACTUAL RASTER
    % ========================================================
    %
    % These were reported by the raster but were missing from
    % the previous crosswalk.
    %
    % They are assigned to the closest existing Garlick
    % habitat category used by the current model.
    %
    % ========================================================

    % --------------------------------------------------------
    % Forest / woodland
    % --------------------------------------------------------

    7056    2016
    7057    2016

    % --------------------------------------------------------
    % Shrubland
    % --------------------------------------------------------

    7070    2081

    % --------------------------------------------------------
    % Grassland / steppe
    % --------------------------------------------------------

    7143    2135
    7144    2135

    % --------------------------------------------------------
    % Developed / urban vegetation
    % --------------------------------------------------------

    7900    21
    7901    21
    7902    21

    % --------------------------------------------------------
    % Developed / agricultural / disturbed
    % --------------------------------------------------------

    7920    21
    7921    21
    7922    21
    7923    21
    7924    21

    % --------------------------------------------------------
    % Agriculture
    % --------------------------------------------------------

    7964    82

    % --------------------------------------------------------
    % Barren / disturbed
    % --------------------------------------------------------

    9017    31

    % --------------------------------------------------------
    % Ruderal / introduced vegetation
    % --------------------------------------------------------

    9329    2181
    9829    2181

];


assert(size(crosswalk,2)==2 && all(isfinite(crosswalk(:))) && ...
    all(crosswalk(:)==round(crosswalk(:))), 'Invalid crosswalk codes.');
assert(numel(unique(crosswalk(:,1)))==size(crosswalk,1), 'Duplicate source codes.');

%% ============================================================
% 5. CHECK EVERY RAW LANDFIRE CLASS
% ============================================================

fprintf('\nChecking LANDFIRE EVT classes...\n');


rawClasses = ...
    unique(EVT(EVT > 0));


mappedClasses = ...
    crosswalk(:,1);


unmatchedRaw = ...
    setdiff(rawClasses,mappedClasses);


if ~isempty(unmatchedRaw)

    fprintf('\n');
    fprintf('============================================\n');
    fprintf(' UNMATCHED LANDFIRE EVT CLASSES\n');
    fprintf('============================================\n');

    fprintf('\nThe following raw LANDFIRE EVT classes are not\n');
    fprintf('present in the crosswalk:\n\n');

    fprintf('%s\n', ...
        mat2str(unmatchedRaw'));

    error([ ...
        '\nUnmatched LANDFIRE EVT classes detected.\n' ...
        'Add these classes to the crosswalk before continuing.']);

end


fprintf('All raw LANDFIRE EVT classes are mapped.\n');


%% ============================================================
% 6. CONVERT 30-m LANDFIRE -> 30-m GARLICK EVT
% ============================================================

fprintf('\nApplying LANDFIRE -> Garlick crosswalk...\n');


PaperEVT30 = ...
    zeros(size(EVT));


for k = 1:size(crosswalk,1)

    rawCode = ...
        crosswalk(k,1);

    paperCode = ...
        crosswalk(k,2);


    mask = ...
        EVT == rawCode;


    PaperEVT30(mask) = ...
        paperCode;

end


fprintf('Crosswalk applied successfully.\n');


%% ============================================================
% 7. AGGREGATE CONVERTED LANDSCAPE TO 600 m
% ============================================================
%
% IMPORTANT:
%
% Crosswalk conversion occurs BEFORE aggregation.
%
% Each 600-m cell contains:
%
%       20 x 20 = 400
%
% 30-m pixels.
%
% The dominant Garlick EVT class is assigned to the
% 600-m model cell.
%
% ============================================================

[nRows,nCols] = ...
    size(PaperEVT30);


nModelRows = ...
    floor(nRows / aggregationFactor);


nModelCols = ...
    floor(nCols / aggregationFactor);


usedRows = ...
    nModelRows * aggregationFactor;


usedCols = ...
    nModelCols * aggregationFactor;


PaperEVT30 = ...
    PaperEVT30( ...
        1:usedRows, ...
        1:usedCols);


% Cell-centered river boundary. Coordinates refer to the cropped grid.
if ~isfield(params,'riverEndpoints') || isempty(params.riverEndpoints)
    error('Set params.riverEndpoints to two verified [column,row] endpoints in main.m.');
end
P = params.riverEndpoints;
validateattributes(P,{'numeric'},{'size',[2 2],'real','finite'});
if all(P(1,:)==P(2,:)), error('River endpoints must differ.'); end
[X,Y] = meshgrid(1:nModelCols,1:nModelRows);
v = P(2,:)-P(1,:);
side = v(1)*(Y-P(1,2))-v(2)*(X-P(1,1));
k = params.riverKeepFraction .* [nModelCols,nModelRows];
keepSide = v(1)*(k(2)-P(1,2))-v(2)*(k(1)-P(1,1));
if keepSide==0, error('Retained-side reference lies on river.'); end
DomainMask = side*sign(keepSide)>=0;
if ~any(DomainMask(:)) || all(DomainMask(:)), error('River must divide the grid.'); end
DomainMaskFine = repelem(DomainMask,aggregationFactor,aggregationFactor);
if any(PaperEVT30(DomainMaskFine)<=0), error('Active domain contains unclassified fine pixels.'); end
PaperEVT30(~DomainMaskFine)=0;
fprintf('Active study area: %.2f km^2\n',nnz(DomainMask)*cellArea);
Landscape = zeros(nModelRows,nModelCols);


fprintf('\nAggregating to 600-m model grid...\n');


for i = 1:nModelRows

    rowStart = ...
        (i-1)*aggregationFactor + 1;

    rowEnd = ...
        i*aggregationFactor;


    for j = 1:nModelCols

        colStart = ...
            (j-1)*aggregationFactor + 1;

        colEnd = ...
            j*aggregationFactor;


        block = ...
            PaperEVT30( ...
                rowStart:rowEnd, ...
                colStart:colEnd);


        block = ...
            block(block > 0);


        if isempty(block)

            Landscape(i,j) = 0;

        else

            Landscape(i,j) = mode(block);

        end

    end

end


fprintf('600-m Garlick landscape created.\n');


fprintf('  Model grid size: %d x %d\n', ...
    nModelRows,nModelCols);

fprintf('  Physical extent: %.2f km x %.2f km\n', ...
    nModelCols * modelResolution, ...
    nModelRows * modelResolution);


%% ============================================================
% 8-15. GARLICK TABLE 2 AND VALIDATION (km^2/day)
% Columns: EVT, M winter, F winter, M summer, F summer,
%          M breeding, F breeding.
% ============================================================
paperMotilityTable = [
      11  0.10  0.22  0.29  0.40  0.27  0.99
      21  0.57  0.44  0.16  0.12  0.25  0.05
      22  0.54  0.38  0.07  0.08  0.03  0.02
      23  0.42  0.41  0.40  1.30  0.41  0.96
      31  0.44  0.37  0.12  0.06  0.20  0.43
      81  0.51  0.31  0.08  0.36  0.17  0.03
      82  1.43  0.62  0.14  0.05  0.19  0.52
    2001  0.41  0.51  0.29  0.14  0.53  1.30
    2006  0.82  1.56  0.09  0.08  0.21  12.96
    2011  0.29  0.23  0.05  0.03  0.12  0.04
    2016  0.27  0.19  0.11  0.05  0.19  0.07
    2051  0.23  0.20  0.15  0.04  0.10  0.06
    2052  0.53  0.64  0.11  0.07  0.56  0.06
    2054  0.23  0.23  0.15  0.04  0.19  0.04
    2055  1.73  0.97  0.08  0.03  0.56  12.96
    2057  12.96  0.18  0.12  0.08  0.95  12.96
    2061  0.66  0.40  0.08  0.05  0.23  0.02
    2062  0.44  0.28  0.16  0.02  0.11  0.04
    2064  0.29  0.23  0.10  0.04  0.17  0.07
    2066  0.73  0.31  1.10  3.33  0.88  0.51
    2080  0.20  0.15  0.15  0.04  0.15  0.06
    2081  0.32  0.21  0.12  0.46  0.19  0.25
    2086  0.47  0.36  0.19  0.08  0.11  0.34
    2093  0.72  0.64  0.10  5.83  0.70  0.22
    2103  0.13  0.31  0.15  0.02  0.18  0.05
    2107  0.81  0.31  0.09  0.13  12.96  0.08
    2117  0.28  0.33  0.18  0.02  0.23  0.05
    2126  0.27  0.12  0.08  0.11  0.31  0.03
    2135  0.28  0.32  0.36  0.61  0.08  0.38
    2153  0.33  0.20  0.10  0.65  0.33  0.08
    2159  0.29  0.18  0.14  0.04  0.20  0.08
    2160  0.52  0.12  0.07  0.03  0.57  0.08
    2180  0.34  0.22  0.19  0.04  0.18  0.12
    2181  0.27  0.17  0.18  0.24  0.13  0.06
    2210  0.26  0.20  0.20  0.11  0.19  0.13
    2214  0.28  0.22  0.07  0.05  0.15  0.06
    2217  0.21  0.20  0.08  0.03  0.08  0.05
    2220  0.22  0.14  0.20  0.10  0.38  0.03
];

paperEVT = paperMotilityTable(:,1);
paperMaleWinter = paperMotilityTable(:,2);
paperFemaleWinter = paperMotilityTable(:,3);
paperMaleSummer = paperMotilityTable(:,4);
paperFemaleSummer = paperMotilityTable(:,5);
paperMaleBreeding = paperMotilityTable(:,6);
paperFemaleBreeding = paperMotilityTable(:,7);

paperHabitatNames = [
    "Open water"
    "Dev. open space"
    "Dev. low intensity"
    "Dev. med. Intensity"
    "Barren"
    "Pasture/hay"
    "Irrigated crops"
    "Sparse veg."
    "Alpine sparse veg."
    "Aspen"
    "Pinyon-juniper"
    "Dry mixed conifer"
    "Mixed conifer"
    "Ponderosa pine woodland"
    "Dry spruce-fir"
    "Subalpine limber pine"
    "Aspen/mixed conifer"
    "Mtn. mahogany"
    "Low sagebrush"
    "Saltbrush scrub"
    "Big sagebrush"
    "Salt desert scrub"
    "Foothill scrub"
    "Sand shrubland"
    "Semi-desert chaparral"
    "Gambel oak"
    "Ponderosa pine savanna"
    "Sagebrush steppe"
    "Semi-desert grassland"
    "Greasewood flat"
    "Riparian"
    "Subalpine riparian"
    "Intro. riparian"
    "Annual grass"
    "Shrubland-blackbrush"
    "Shrubland-manzanita"
    "Shrubland-Gambel oak"
    "Shrubland-big sagebrush"
];
paperHabitatPercent = [0.14; 0.11; 0.11; 0.01; 4.97; 0.78; 0.03; 0.27; 0.87; 4.75; 33.96; 1.19; 0.21; 5.48; 1.82; 0.06; 1.65; 0.22; 0.54; 0.04; 12.82; 1.12; 0.27; 0.06; 0.03; 0.05; 0.05; 0.33; 0.56; 0.26; 2.97; 0.31; 0.81; 2.19; 14.33; 0.11; 6.1; 0.21];

assert(isequal(size(paperMotilityTable),[38,7]), 'Invalid motility table size.');
assert(numel(unique(paperEVT)) == 38, 'Duplicate Garlick codes.');
motilityValues = paperMotilityTable(:,2:7);
assert(all(isfinite(motilityValues(:)) & motilityValues(:)>0), 'Invalid motility values.');
assert(all(ismember(crosswalk(:,2),paperEVT)), 'Unknown Garlick target code.');
fprintf('Garlick table: %d habitats, %d coefficients, %d fallback entries.\n', ...
    numel(paperEVT),numel(motilityValues),nnz(motilityValues==12.96));

% Optional official attribute table: missing data must not prevent simulation.
attributeFile = fullfile(fileparts(tifFile),'LF2025_EVT_Attributes.csv');
modernName = repmat("UNVERIFIED",size(crosswalk,1),1);
found = false(size(crosswalk,1),1);
if isfile(attributeFile)
    attrs = readtable(attributeFile);
    assert(all(ismember({'VALUE','EVT_NAME'},attrs.Properties.VariableNames)), ...
        'Attribute CSV requires VALUE and EVT_NAME columns.');
    codes = str2double(string(attrs.VALUE));
    assert(all(isfinite(codes)) && numel(unique(codes))==numel(codes), ...
        'Invalid or duplicate attribute codes.');
    [found,loc] = ismember(crosswalk(:,1),codes);
    modernName(found) = string(attrs.EVT_NAME(loc(found)));
else
    warning('Official EVT attribute CSV missing; ecological crosswalk remains unverified.');
end
[~,targetIndex] = ismember(crosswalk(:,2),paperEVT);
CrosswalkAudit = table(crosswalk(:,1),modernName,crosswalk(:,2), ...
    paperHabitatNames(targetIndex),found, ...
    'VariableNames',{'LANDFIRE2025Code','LANDFIRE2025Name','GarlickCode','GarlickName','FoundInOfficialTable'});
validPixels = PaperEVT30 > 0;
assert(nnz(validPixels)>0,'No classified habitat pixels.');
habitatCounts = arrayfun(@(code) nnz(PaperEVT30==code),paperEVT);
assert(sum(habitatCounts)==nnz(validPixels),'Unrecognized classified pixels.');
HabitatSummary = table(paperEVT,paperHabitatNames,habitatCounts, ...
    habitatCounts.*landfireResolution^2,100.*habitatCounts./nnz(validPixels), ...
    paperHabitatPercent,'VariableNames', ...
    {'GarlickEVT','Habitat','PixelCount','AreaKm2','Percentage','PublishedPercentage'});
writetable(CrosswalkAudit,'GarlickCrosswalkAudit.csv');
writetable(HabitatSummary,'GarlickHabitatComposition.csv');

%% ============================================================
% 16. CREATE SIX SEASONAL MOTILITY FIELDS AT 30 m
% ============================================================

MuFemaleFineWinter   = nan(size(PaperEVT30));
MuFemaleFineSummer   = nan(size(PaperEVT30));
MuFemaleFineBreeding = nan(size(PaperEVT30));

MuMaleFineWinter     = nan(size(PaperEVT30));
MuMaleFineSummer     = nan(size(PaperEVT30));
MuMaleFineBreeding   = nan(size(PaperEVT30));

fprintf('\nAssigning fine-scale seasonal motilities...\n');

for k = 1:length(paperEVT)

    code = paperEVT(k);

    % Identify habitat on the ORIGINAL 30 m raster
    mask = PaperEVT30 == code;

    % Assign the corresponding Garlick motility
    MuFemaleFineWinter(mask) = paperFemaleWinter(k);
    MuFemaleFineSummer(mask) = paperFemaleSummer(k);
    MuFemaleFineBreeding(mask) = paperFemaleBreeding(k);

    MuMaleFineWinter(mask) = paperMaleWinter(k);
    MuMaleFineSummer(mask) = paperMaleSummer(k);
    MuMaleFineBreeding(mask) = paperMaleBreeding(k);

end

% Check every classified pixel against the corresponding table entry.
for k = 1:numel(paperEVT)
    mask = PaperEVT30 == paperEVT(k);
    assert(all(MuMaleFineWinter(mask)==paperMaleWinter(k)), 'Incorrect MuMaleFineWinter assignment.');
    assert(all(MuFemaleFineWinter(mask)==paperFemaleWinter(k)), 'Incorrect MuFemaleFineWinter assignment.');
    assert(all(MuMaleFineSummer(mask)==paperMaleSummer(k)), 'Incorrect MuMaleFineSummer assignment.');
    assert(all(MuFemaleFineSummer(mask)==paperFemaleSummer(k)), 'Incorrect MuFemaleFineSummer assignment.');
    assert(all(MuMaleFineBreeding(mask)==paperMaleBreeding(k)), 'Incorrect MuMaleFineBreeding assignment.');
    assert(all(MuFemaleFineBreeding(mask)==paperFemaleBreeding(k)), 'Incorrect MuFemaleFineBreeding assignment.');
end
fprintf('All six fine motility assignments passed.\n');

%% ============================================================
% 17. VALIDATE FINE-SCALE MOTILITY FIELDS
% ============================================================

fineMotilityFields = {
    MuFemaleFineWinter
    MuFemaleFineSummer
    MuFemaleFineBreeding
    MuMaleFineWinter
    MuMaleFineSummer
    MuMaleFineBreeding
    };

fineMotilityNames = {
    'Female Winter'
    'Female Summer'
    'Female Breeding'
    'Male Winter'
    'Male Summer'
    'Male Breeding'
    };

for s = 1:numel(fineMotilityFields)

    field = fineMotilityFields{s};

    % Every classified habitat pixel must have a motility
    classified = PaperEVT30 > 0;

    if any(~isfinite(field(classified))) || ...
            any(field(classified) <= 0)

        error('Invalid fine-scale motility: %s', ...
            fineMotilityNames{s});

    end

end

fprintf('All fine-scale motility fields validated.\n');

%% ============================================================
% 18. VALIDATE FINE-SCALE MOTILITY COVERAGE
% ============================================================

% PaperEVT30 == 0 represents pixels that were not assigned a
% Garlick habitat class. Such pixels remain NaN in the fine
% motility fields and are excluded from habitat-based averages.

classifiedFine = PaperEVT30 > 0;

if ~any(classifiedFine(:))
    error('No classified LANDFIRE pixels remain after cropping.');
end

% Confirm that all six fine-scale fields have matching dimensions.
fineFieldSizes = cellfun(@size, fineMotilityFields, ...
    'UniformOutput', false);

for k = 2:numel(fineFieldSizes)
    if ~isequal(fineFieldSizes{1}, fineFieldSizes{k})
        error('Fine-scale motility fields have inconsistent dimensions.');
    end
end

fprintf('Fine-scale motility coverage checks passed.\n');


%% ============================================================
% 19. DEFINE FINE-SCALE AND MODEL-GRID AGGREGATION
% ============================================================

finePerModelCell = aggregationFactor;       % 20 fine pixels = 600 m
modelCellsPerHomBlock = homogenizationFactor; % 5 model cells = 3 km
fineCellArea = landfireResolution^2;        % km^2 per 30-m pixel
expectedCellArea = modelResolution^2;       % km^2 per 600-m cell

if abs(cellArea - expectedCellArea) > 1e-10
    error(['cellArea must equal modelResolution^2. Expected %.6g km^2, ' ...
           'received %.6g km^2.'], expectedCellArea, cellArea);
end

% Each 600-m model cell must contain exactly 20 x 20 fine pixels.
if size(PaperEVT30,1) ~= nModelRows*finePerModelCell || ...
   size(PaperEVT30,2) ~= nModelCols*finePerModelCell
    error('Fine raster dimensions do not match the 600-m model grid.');
end

fprintf('\nAggregation configuration:\n');
fprintf('  Fine pixels per model cell: %d x %d\n', ...
    finePerModelCell, finePerModelCell);
fprintf('  Model cells per homogenization block: %d x %d\n', ...
    modelCellsPerHomBlock, modelCellsPerHomBlock);
fprintf('  Fine pixel area: %.6f km^2\n', fineCellArea);
fprintf('  Model cell area: %.6f km^2\n', cellArea);


%% ============================================================
% 20. CALCULATE LOCAL 3-km HOMOGENIZED MOTILITIES
% ============================================================

fprintf('\nCalculating local 3-km homogenized motilities...\n');

ParSets = struct();
ParSets.DomainMask = DomainMask;
ParSets.DomainMaskFine = DomainMaskFine;
ParSets.riverEndpoints = P;
seasonNames = {'Summer','Breeding','Winter'};

for s = 1:numel(seasonNames)

    season = seasonNames{s};

    % Retrieve original 30-m motility fields.
    MuFfine = eval(['MuFemaleFine' season]);
    MuMfine = eval(['MuMaleFine' season]);

    % Local harmonic mean:
    % mubar = 1 / mean(1/mu) over each 3-km block.
    meanInvMuF = localBlockAverageToModelGrid( ...
        1 ./ MuFfine, finePerModelCell, modelCellsPerHomBlock);

    meanInvMuM = localBlockAverageToModelGrid( ...
        1 ./ MuMfine, finePerModelCell, modelCellsPerHomBlock);

    mubarF = 1 ./ meanInvMuF;
    mubarM = 1 ./ meanInvMuM;

    % Normalize the fine-scale Garlick susceptible distributions
    % so their spatial integrals equal NF and NM, respectively.
    CFseason = NF / ...
        (sum(1 ./ MuFfine(:),'omitnan') * fineCellArea);

    CMseason = NM / ...
        (sum(1 ./ MuMfine(:),'omitnan') * fineCellArea);

    SHatFfine = CFseason ./ MuFfine;
    SHatMfine = CMseason ./ MuMfine;

    % Store local 3-km coefficients on the 600-m model grid.
    ParSets.(['mubarFemale' season]) = mubarF;
    ParSets.(['mubarMale' season]) = mubarM;

    ParSets.(['meanInvMuF' season]) = meanInvMuF;
    ParSets.(['meanInvMuM' season]) = meanInvMuM;

    % Store the seasonal normalization constants.
    ParSets.(['CF' season]) = CFseason;
    ParSets.(['CM' season]) = CMseason;

    % Retain fine-scale susceptible fields for subsequent
    % calculation of the paper's locally averaged reaction terms.
    ParSets.(['SHatFemaleFine' season]) = SHatFfine;
    ParSets.(['SHatMaleFine' season]) = SHatMfine;

end

fprintf('Local 3-km motility homogenization complete.\n');


%% ============================================================
% 21. AGGREGATE FINE-SCALE FIELDS TO THE 600-m MODEL GRID
% ============================================================

% The simulation grid is 600 m. Keep the original 30-m fields in
% ParSets, but also provide 600-m fields for compatibility with
% the current model-grid solver interface.
%
% The 600-m physical motility fields below are arithmetic averages
% within each 600-m cell. They are descriptive/model-grid fields;
% they are NOT the 3-km homogenized coefficients. The latter are
% stored separately as MuFemaleHom* and MuMaleHom*.

for s = 1:numel(seasonNames)

    season = seasonNames{s};

    MuFfine = eval(['MuFemaleFine' season]);
    MuMfine = eval(['MuMaleFine' season]);

    SHatFfine = ParSets.(['SHatFemaleFine' season]);
    SHatMfine = ParSets.(['SHatMaleFine' season]);

    MuFmodel = localFineToModelGrid( ...
        MuFfine, finePerModelCell, false);

    MuMmodel = localFineToModelGrid( ...
        MuMfine, finePerModelCell, false);

    % For population densities, NoData pixels contribute zero
    % population area. Dividing by all 400 pixels per model cell
    % preserves the fine-grid population integral on the 600-m grid.
    SFmodel = localFineToModelGrid( ...
        SHatFfine, finePerModelCell, true);

    SMmodel = localFineToModelGrid( ...
        SHatMfine, finePerModelCell, true);

    % Positive placeholders outside domain prevent undefined arithmetic.
    MuFfine(~DomainMaskFine)=1; MuMfine(~DomainMaskFine)=1;
    MuFmodel(~DomainMask)=1; MuMmodel(~DomainMask)=1;
    ParSets.(['MuFemaleFine' season]) = MuFfine;
    ParSets.(['MuMaleFine' season]) = MuMfine;

    ParSets.(['MuFemale' season]) = MuFmodel;
    ParSets.(['MuMale' season]) = MuMmodel;

    ParSets.(['SHatFemale' season]) = SFmodel;
    ParSets.(['SHatMale' season]) = SMmodel;

end


%% ============================================================
% 22. STORE HOMOGENIZED MOTILITY FIELDS
% ============================================================

ParSets.MuFemaleHomSummer = ParSets.mubarFemaleSummer;
ParSets.MuFemaleHomBreeding = ParSets.mubarFemaleBreeding;
ParSets.MuFemaleHomWinter = ParSets.mubarFemaleWinter;

ParSets.MuMaleHomSummer = ParSets.mubarMaleSummer;
ParSets.MuMaleHomBreeding = ParSets.mubarMaleBreeding;
ParSets.MuMaleHomWinter = ParSets.mubarMaleWinter;


%% ============================================================
% 23. STORE SPATIAL MODEL INFORMATION
% ============================================================

ParSets.modelResolution = modelResolution;
ParSets.landfireResolution = landfireResolution;
ParSets.homogenizationResolution = homogenizationResolution;

ParSets.aggregationFactor = aggregationFactor;
ParSets.homogenizationFactor = homogenizationFactor;

ParSets.fineCellArea = fineCellArea;
ParSets.modelCellArea = cellArea;

ParSets.Landscape = Landscape;
ParSets.PaperEVT30 = PaperEVT30;
ParSets.paperMotilityTable = paperMotilityTable;
ParSets.paperEVT = paperEVT;
ParSets.crosswalk = crosswalk;
ParSets.crosswalkAudit = CrosswalkAudit;
ParSets.habitatSummary = HabitatSummary;
ParSets.motilityUnits = 'km^2/day';
ParSets.motilitySource = 'Garlick et al. (2014), Table 2, p. 385';
ParSets.landfireVersion = 'LF2025 (user-supplied raster)';


%% ============================================================
% 24. CREATE MOTILITY OUTPUT STRUCTURES
% ============================================================

Mu = struct();

% 30-m source motility fields.
Mu.FemaleFineSummer = MuFemaleFineSummer;
Mu.FemaleFineBreeding = MuFemaleFineBreeding;
Mu.FemaleFineWinter = MuFemaleFineWinter;

Mu.MaleFineSummer = MuMaleFineSummer;
Mu.MaleFineBreeding = MuMaleFineBreeding;
Mu.MaleFineWinter = MuMaleFineWinter;

% 600-m model-grid motility fields.
Mu.FemaleSummer = ParSets.MuFemaleSummer;
Mu.FemaleBreeding = ParSets.MuFemaleBreeding;
Mu.FemaleWinter = ParSets.MuFemaleWinter;

Mu.MaleSummer = ParSets.MuMaleSummer;
Mu.MaleBreeding = ParSets.MuMaleBreeding;
Mu.MaleWinter = ParSets.MuMaleWinter;

% 600-m representation of the local 3-km homogenized motilities.
Mu.FemaleHomSummer = ParSets.mubarFemaleSummer;
Mu.FemaleHomBreeding = ParSets.mubarFemaleBreeding;
Mu.FemaleHomWinter = ParSets.mubarFemaleWinter;

Mu.MaleHomSummer = ParSets.mubarMaleSummer;
Mu.MaleHomBreeding = ParSets.mubarMaleBreeding;
Mu.MaleHomWinter = ParSets.mubarMaleWinter;


%% ============================================================
% 25. CREATE MUBAR OUTPUT STRUCTURE
% ============================================================

mubar = struct();

mubar.FemaleSummer = ParSets.mubarFemaleSummer;
mubar.FemaleBreeding = ParSets.mubarFemaleBreeding;
mubar.FemaleWinter = ParSets.mubarFemaleWinter;

mubar.MaleSummer = ParSets.mubarMaleSummer;
mubar.MaleBreeding = ParSets.mubarMaleBreeding;
mubar.MaleWinter = ParSets.mubarMaleWinter;


%% ============================================================
% 26. INITIALIZE SUMMER SUSCEPTIBLE POPULATIONS
% ============================================================

% The model starts in summer. The fine-scale Garlick steady-state
% fields are aggregated to 600-m cell-average densities for the
% current solver interface.
%
% The normalization constants CF and CM are those calculated
% from the fine 30-m summer motility fields above.

CF = ParSets.CFSummer;
CM = ParSets.CMSummer;

SF = ParSets.SHatFemaleSummer;
SM = ParSets.SHatMaleSummer;

SS0A = SF + SM;


%% ============================================================
% 27. CHECK POPULATION CONSERVATION
% ============================================================

NF_check = sum(SF(:)) * cellArea;
NM_check = sum(SM(:)) * cellArea;

populationTolerance = 1e-8;

if abs(NF_check - NF) > populationTolerance * max(1,abs(NF))
    error(['Female population was not conserved during 30-m to ' ...
           '600-m aggregation. Requested %.12g; calculated %.12g.'], ...
           NF, NF_check);
end

if abs(NM_check - NM) > populationTolerance * max(1,abs(NM))
    error(['Male population was not conserved during 30-m to ' ...
           '600-m aggregation. Requested %.12g; calculated %.12g.'], ...
           NM, NM_check);
end

fprintf('\n');
fprintf('============================================\n');
fprintf(' INITIAL GARLICK POPULATION\n');
fprintf('============================================\n');

fprintf('\nFemale population:\n');
fprintf('  Requested:  %.8f\n', NF);
fprintf('  Calculated: %.8f\n', NF_check);

fprintf('\nMale population:\n');
fprintf('  Requested:  %.8f\n', NM);
fprintf('  Calculated: %.8f\n', NM_check);

fprintf('\nTotal population:\n');
fprintf('  Requested:  %.8f\n', NF + NM);
fprintf('  Calculated: %.8f\n', NF_check + NM_check);


%% ============================================================
% 28. MOTILITY SUMMARY
% ============================================================

fprintf('\n');
fprintf('============================================\n');
fprintf(' MOTILITY SUMMARY\n');
fprintf('============================================\n');

fprintf('\nFine-scale female motility ranges (30 m):\n');
fprintf('  Summer:   %.6g - %.6g\n', ...
    min(MuFemaleFineSummer(:),[],'omitnan'), ...
    max(MuFemaleFineSummer(:),[],'omitnan'));
fprintf('  Breeding: %.6g - %.6g\n', ...
    min(MuFemaleFineBreeding(:),[],'omitnan'), ...
    max(MuFemaleFineBreeding(:),[],'omitnan'));
fprintf('  Winter:   %.6g - %.6g\n', ...
    min(MuFemaleFineWinter(:),[],'omitnan'), ...
    max(MuFemaleFineWinter(:),[],'omitnan'));

fprintf('\nFine-scale male motility ranges (30 m):\n');
fprintf('  Summer:   %.6g - %.6g\n', ...
    min(MuMaleFineSummer(:),[],'omitnan'), ...
    max(MuMaleFineSummer(:),[],'omitnan'));
fprintf('  Breeding: %.6g - %.6g\n', ...
    min(MuMaleFineBreeding(:),[],'omitnan'), ...
    max(MuMaleFineBreeding(:),[],'omitnan'));
fprintf('  Winter:   %.6g - %.6g\n', ...
    min(MuMaleFineWinter(:),[],'omitnan'), ...
    max(MuMaleFineWinter(:),[],'omitnan'));

fprintf('\nLocal homogenized female motility ranges (3 km):\n');
fprintf('  Summer:   %.6g - %.6g\n', ...
    min(mubar.FemaleSummer(:)), max(mubar.FemaleSummer(:)));
fprintf('  Breeding: %.6g - %.6g\n', ...
    min(mubar.FemaleBreeding(:)), max(mubar.FemaleBreeding(:)));
fprintf('  Winter:   %.6g - %.6g\n', ...
    min(mubar.FemaleWinter(:)), max(mubar.FemaleWinter(:)));

fprintf('\nLocal homogenized male motility ranges (3 km):\n');
fprintf('  Summer:   %.6g - %.6g\n', ...
    min(mubar.MaleSummer(:)), max(mubar.MaleSummer(:)));
fprintf('  Breeding: %.6g - %.6g\n', ...
    min(mubar.MaleBreeding(:)), max(mubar.MaleBreeding(:)));
fprintf('  Winter:   %.6g - %.6g\n', ...
    min(mubar.MaleWinter(:)), max(mubar.MaleWinter(:)));

fprintf('\n');
fprintf('Spatial background complete.\n');


%% ============================================================
% END OF MAIN FUNCTION
% ============================================================

end


%% ============================================================
% LOCAL FUNCTION 1: 30-m -> 600-m CELL AVERAGE
% ============================================================

function modelField = localFineToModelGrid( ...
    fineField, aggregationFactor, missingAsZero)

[nFineRows,nFineCols] = size(fineField);

nModelRows = floor(nFineRows / aggregationFactor);
nModelCols = floor(nFineCols / aggregationFactor);

modelField = zeros(nModelRows,nModelCols);

for i = 1:nModelRows

    rowStart = (i-1)*aggregationFactor + 1;
    rowEnd = i*aggregationFactor;

    for j = 1:nModelCols

        colStart = (j-1)*aggregationFactor + 1;
        colEnd = j*aggregationFactor;

        block = fineField(rowStart:rowEnd,colStart:colEnd);
        valid = isfinite(block);

        if ~any(valid(:))
            modelField(i,j) = 0;
        elseif missingAsZero
            % Divide by the full block size so NoData pixels
            % contribute zero density and the integrated population
            % is conserved using the full 600-m cell area.
            modelField(i,j) = sum(block(valid)) / numel(block);
        else
            % Motility averages are conditional on classified
            % habitat pixels; NoData is not a motility value.
            modelField(i,j) = mean(block(valid));
        end

    end
end

end


%% ============================================================
% LOCAL FUNCTION 2: 30-m -> LOCAL 3-km AVERAGE ON 600-m GRID
% ============================================================

function averagedField = localBlockAverageToModelGrid( ...
    fineField, finePerModelCell, modelCellsPerHomBlock)

[nFineRows,nFineCols] = size(fineField);

nModelRows = floor(nFineRows / finePerModelCell);
nModelCols = floor(nFineCols / finePerModelCell);

averagedField = nan(nModelRows,nModelCols);

for rStart = 1:modelCellsPerHomBlock:nModelRows

    rEnd = min( ...
        rStart + modelCellsPerHomBlock - 1, ...
        nModelRows);

    fineRStart = (rStart-1)*finePerModelCell + 1;
    fineREnd = rEnd*finePerModelCell;

    for cStart = 1:modelCellsPerHomBlock:nModelCols

        cEnd = min( ...
            cStart + modelCellsPerHomBlock - 1, ...
            nModelCols);

        fineCStart = (cStart-1)*finePerModelCell + 1;
        fineCEnd = cEnd*finePerModelCell;

        block = fineField( ...
            fineRStart:fineREnd, ...
            fineCStart:fineCEnd);

        valid = isfinite(block);

        if ~any(valid(:))
            avgValue = 1; % unused placeholder in entirely inactive block
        else
            avgValue = mean(block(valid));
        end

        % Assign one 3-km local average to all 600-m cells
        % contained in that 3-km block.
        averagedField(rStart:rEnd,cStart:cEnd) = avgValue;

    end
end

end


%% ============================================================
% LOCAL FUNCTION 3: ROBUST LANDFIRE TIFF READER
% ============================================================
function EVT = readLandfireRaster(tifFile)

try
    EVT = imread(tifFile);
    return;
catch ME
    imreadError = ME.message;
end

% Restore default image formats only if TIFF registration is missing.
try
    if isempty(imformats('tif'))
        imformats('factory');
        EVT = imread(tifFile);
        return;
    end
catch
    % Continue to independent readers.
end

geoError = 'readgeoraster is unavailable.';
if exist('readgeoraster','file') ~= 0
    try
        % Preserve native categorical raster values.
        EVT = readgeoraster(tifFile);
        fprintf('  Raster loaded using readgeoraster.\n');
        return;
    catch ME
        geoError = ME.message;
    end
end

try
    t = Tiff(tifFile,'r');
    cleanup = onCleanup(@() close(t));
    EVT = read(t);
    fprintf('  Raster loaded using Tiff class.\n');
    return;
catch ME
    tiffError = ME.message;
end

error('buildBackground:RasterReadFailed', ...
    ['Unable to read LANDFIRE raster: %s\n' ...
     'imread: %s\nreadgeoraster: %s\nTiff: %s\n' ...
     'Check that the file is a valid TIFF and MATLAB TIFF support is installed.'], ...
    char(tifFile), imreadError, geoError, tiffError);
end
