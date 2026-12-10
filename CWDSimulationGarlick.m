function results = CWDSimulationGarlick( ...
    params, ...
    Landscape, ...
    ParSets, ...
    Mu, ...
    mubar, ...
    SF0, ...
    SM0, ...
    IF0, ...
    IM0, ...
    H0, ...
    CF, ...
    CM)

% ============================================================
% HOMOGENIZED GARLICK et al. (2014) CWD MODEL
% ============================================================
%
% This implementation uses the homogenized formulation of
% Garlick et al. (2014), but keeps the simulation in PHYSICAL
% TIME (days).
%
% IMPORTANT:
%
% The equations printed as Eqs. 39-41 in Garlick et al. contain
% 1/omega factors because they are written in the rescaled
% homogenized formulation.
%
% Those 1/omega factors should NOT simply be inserted into a
% physical 5-day timestep. Doing so makes the numerical system
% extremely stiff and produces Inf/NaN values.
%
% This file therefore uses the corresponding physical-time
% formulation.
%
%
% STATE VARIABLES
%
%   cIF = homogenized infected-female variable
%   cIM = homogenized infected-male variable
%   H   = averaged environmental hazard scaled by alphaDM
%
% ENVIRONMENTAL HAZARD SCALING
%
%   H = Hphysical / alphaDM
%   Hphysical = alphaDM .* H
%
% Infected densities are represented in physical deer-density
% units, and time is represented in physical days.
%
%
% PHYSICAL INFECTED DENSITIES
%
%   IF_fine = cIF_fine ./ MuFemaleFine
%   IM_fine = cIM_fine ./ MuMaleFine
%
%
% SUSCEPTIBLE STEADY-STATE APPROXIMATION
%
%   SF = CF .* RF
%   SM = CM .* RM
%
%
% The susceptible populations are held at the Garlick
% steady-state values reconstructed for the selected season.
%
%
% NUMERICAL METHOD
%
%   Reaction: exact matrix exponential
%   Diffusion: ADI
%   Splitting: reaction half-step
%               diffusion full-step
%               reaction half-step
%
% ============================================================


%% ============================================================
% 1. PARAMETERS
% ============================================================

dt = params.dt;
T  = params.T;

dx = params.dx;
dy = params.dy;

cellArea = params.cellArea;


betaFF = params.betaFF;
betaMF = params.betaMF;

betaFM = params.betaFM;
betaMM = params.betaMM;


gammaF = params.gammaF;
gammaM = params.gammaM;


alphaF = params.alphaF;
alphaM = params.alphaM;

alphaDF = params.alphaDF;
alphaDM = params.alphaDM;


omega = params.omega;

delta = params.delta;

phi = params.phi;

% Optional numerical validation settings.
diffusionOnly = false;
enablePositivityClipping = true;
conservationTolerance = 1e-10;

if isfield(params,'diffusionOnly')
    diffusionOnly = params.diffusionOnly;
end
if isfield(params,'enablePositivityClipping')
    enablePositivityClipping = params.enablePositivityClipping;
end
if isfield(params,'conservationTolerance')
    conservationTolerance = params.conservationTolerance;
end
validateattributes(diffusionOnly,{'logical','numeric'},{'scalar','binary'});
validateattributes(enablePositivityClipping,{'logical','numeric'},{'scalar','binary'});
validateattributes(conservationTolerance,{'numeric'},{'scalar','real','finite','positive'});


%% ============================================================
% 2. CURRENT MOTILITY
% ============================================================

MuFemale = params.MuFemale;
MuMale   = params.MuMale;


% Make sure the motility fields are valid.

if any(~isfinite(MuFemale(:))) || ...
   any(MuFemale(:) <= 0)

    error( ...
        'Female motility contains zero, negative, or nonfinite values.');

end


if any(~isfinite(MuMale(:))) || ...
   any(MuMale(:) <= 0)

    error( ...
        'Male motility contains zero, negative, or nonfinite values.');

end


%% ============================================================
% 3. SEASONAL HOMOGENIZED MOTILITIES AND FINE-SCALE FIELDS
% ============================================================

% The main program begins in summer unless params.currentSeason
% explicitly selects another season. The same season must be used
% for MuFemale, MuMale, mubar, and the fine-scale ParSets fields.
if isfield(params,'currentSeason') && ~isempty(params.currentSeason)
    season = validatestring(params.currentSeason, ...
        {'Summer','Breeding','Winter'});
else
    season = 'Summer';
end

fineFemaleName = ['MuFemaleFine' season];
fineMaleName   = ['MuMaleFine' season];
mubarFemaleName = ['Female' season];
mubarMaleName   = ['Male' season];

if ~isfield(ParSets,fineFemaleName) || ~isfield(ParSets,fineMaleName)
    error(['ParSets must contain the original 30 m fields %s and %s. ' ...
           'Update buildBackground before running this solver.'], ...
           fineFemaleName,fineMaleName);
end

% Select matching coarse motility fields when supplied by buildBackground.
if isfield(ParSets,['MuFemale' season]) && isfield(ParSets,['MuMale' season])
    MuFemale = ParSets.(['MuFemale' season]);
    MuMale = ParSets.(['MuMale' season]);
end

MuFemaleFine = ParSets.(fineFemaleName);
MuMaleFine   = ParSets.(fineMaleName);

% Use the seasonal normalization constants computed from the original
% 30 m motility rasters in buildBackground. These are the constants
% associated with S_hat_F = C_F/mu_F and S_hat_M = C_M/mu_M.
cfName = ['CF' season];
cmName = ['CM' season];
if isfield(ParSets,cfName) && isfield(ParSets,cmName)
    CF = ParSets.(cfName);
    CM = ParSets.(cmName);
else
    error(['ParSets must contain the fine-scale seasonal population ' ...
           'normalizers %s and %s.'],cfName,cmName);
end

if ~isfield(mubar,mubarFemaleName) || ~isfield(mubar,mubarMaleName)
    error('Missing local homogenized motility fields for season %s.',season);
end

mubarF = mubar.(mubarFemaleName);
mubarM = mubar.(mubarMaleName);

if ~isequal(size(mubarF),size(MuFemale),size(mubarM),size(MuMale))
    error('600 m motility and homogenized motility fields must have matching sizes.');
end

if any(~isfinite(MuFemale(:))) || any(MuFemale(:)<=0) || ...
   any(~isfinite(MuMale(:)))   || any(MuMale(:)<=0)
    error('600 m physical motility fields must be finite and positive.');
end

if any(~isfinite(MuFemaleFine(:)) | MuFemaleFine(:)<=0) || ...
   any(~isfinite(MuMaleFine(:))   | MuMaleFine(:)<=0)
    error('30 m fine-scale motility fields must be finite and positive.');
end

if any(~isfinite(mubarF(:)) | mubarF(:)<=0) || ...
   any(~isfinite(mubarM(:)) | mubarM(:)<=0)
    error('Local homogenized motility fields must be finite and positive.');
end

% Reconstruct cell-average infected densities from 30 m motility.
% The transformed field is treated as constant within each 600 m cell.
finePerModel = 20;
if abs(dx-0.6)>1e-10 || abs(dy-0.6)>1e-10 || abs(cellArea-0.36)>1e-10
    error('Reconstruction requires 600 m cells and area in km^2.');
end
DomainMask = ParSets.DomainMask;
RF = averageFineToModelGrid(1./MuFemaleFine,size(MuFemale),finePerModel);
RM = averageFineToModelGrid(1./MuMaleFine,size(MuMale),finePerModel);
if any(~isfinite(RF(:)) | RF(:)<=0) || any(~isfinite(RM(:)) | RM(:)<=0)
    error('Invalid reciprocal motility averages.');
end

% This solver currently implements one selected season per call.
% Seasonal transitions require rebuilding susceptible constants and
% reaction coefficients at each transition; that is a later update.

fprintf('\nUsing %s seasonal motility fields.\n',season);
fprintf('Female local mubar range: %.8g to %.8g\n', ...
    min(mubarF(:)),max(mubarF(:)));
fprintf('Male local mubar range:   %.8g to %.8g\n', ...
    min(mubarM(:)),max(mubarM(:)));


%% ============================================================
% 4. STEADY-STATE SUSCEPTIBLES
% ============================================================

% Use the selected season's fine-scale reciprocal motility.
SF = CF .* RF;
SM = CM .* RM;
SF(~DomainMask)=0; SM(~DomainMask)=0;

if ~isequal(size(SF0),size(SF),size(SM0),size(SM)) || ...
        any(~isfinite(SF0(:)) | SF0(:)<0) || ...
        any(~isfinite(SM0(:)) | SM0(:)<0)
    error('Invalid reference susceptible populations.');
end
if any(~isfinite(SF(:)) | SF(:)<0) || ...
        any(~isfinite(SM(:)) | SM(:)<0)
    error('Invalid seasonal susceptible densities.');
end
checkSF = sum(SF(:))*cellArea;
checkSM = sum(SM(:))*cellArea;
expectedSF = sum(SF0(:))*cellArea;
expectedSM = sum(SM0(:))*cellArea;
if abs(checkSF-expectedSF)>1e-8*max(1,expectedSF)
    error('Female susceptible population mismatch.');
end
if abs(checkSM-expectedSM)>1e-8*max(1,expectedSM)
    error('Male susceptible population mismatch.');
end
fprintf('\nSteady-state female population: %.4f\n',checkSF);
fprintf('Steady-state male population:   %.4f\n',checkSM);

% Cross-check the background fields when available.
if isfield(ParSets,['SHatFemale' season]) && isfield(ParSets,['SHatMale' season])
    refF = ParSets.(['SHatFemale' season]);
    refM = ParSets.(['SHatMale' season]);
    if ~isequal(size(refF),size(SF),size(refM),size(SM))
        error('Background susceptible grid size mismatch.');
    end
    fprintf('Female density reconstruction error: %.3e\n',max(abs(SF(:)-refF(:))));
    fprintf('Male density reconstruction error: %.3e\n',max(abs(SM(:)-refM(:))));
end


%% ============================================================
% 5. INITIAL INFECTED VARIABLES
% ============================================================

cIF = IF0 ./ RF;

cIM = IM0 ./ RM;

% H0 is supplied in scaled environmental hazard units.
% Divide physical initial hazard by alphaDM before passing it in.
H = H0;
if any(cIF(~DomainMask)~=0) || any(cIM(~DomainMask)~=0) || any(H(~DomainMask)~=0)
    error('Initial state outside active domain must be zero.');
end


% Remove tiny numerical negative values.

cIF = max(real(cIF),0);
cIM = max(real(cIM),0);
H   = max(real(H),0);


%% ============================================================
% 6. INITIAL POPULATION
% ============================================================

initialIF = ...
    sum(IF0(:)) * cellArea;

initialIM = ...
    sum(IM0(:)) * cellArea;


%% ============================================================
% 7. SIMULATION SETTINGS
% ============================================================

N = round(T/dt);

outputDt = params.outputDt;

saveEvery = ...
    max(1,round(outputDt/dt));

% Save t=0, each saveEvery-th step, and the final step if it is
% not already on the regular save interval.
numSaved = floor(N/saveEvery) + 1 + double(mod(N,saveEvery) ~= 0);


%% ============================================================
% 8. GRID SIZE
% ============================================================

[L1,L2] = size(SF);


if ~isequal(size(SF),size(SM), ...
            size(cIF),size(cIM),size(H))

    error( ...
        'SF, SM, cIF, cIM, and H must have identical dimensions.');

end


%% ============================================================
% 9. PREALLOCATE OUTPUTS
% ============================================================

time = zeros(numSaved,1);


IFsave = ...
    zeros(L1,L2,numSaved);

IMsave = ...
    zeros(L1,L2,numSaved);

Hsave = ...
    zeros(L1,L2,numSaved);


SFsave = ...
    zeros(L1,L2,numSaved);

SMsave = ...
    zeros(L1,L2,numSaved);


totalIF = zeros(numSaved,1);
totalIM = zeros(numSaved,1);

% Homogenized population and per-step diffusion diagnostics.
totalIFhom = zeros(numSaved,1);
totalIMhom = zeros(numSaved,1);

diffusionMassErrorF = zeros(N,1);
diffusionMassErrorM = zeros(N,1);
diffusionRelativeErrorF = zeros(N,1);
diffusionRelativeErrorM = zeros(N,1);
riverLeakageF=zeros(N,1); riverLeakageM=zeros(N,1);
diffusionMinF = zeros(N,1);
diffusionMinM = zeros(N,1);

% Positivity diagnostics, recorded at every timestep.
diffusionNegativeCellsF = zeros(N,1);
diffusionNegativeCellsM = zeros(N,1);
negativeCellsF = zeros(N,1);
negativeCellsM = zeros(N,1);
negativeCellsH = zeros(N,1);
preClipMinF = zeros(N,1);
preClipMinM = zeros(N,1);
preClipMinH = zeros(N,1);
potentialClipMassF = zeros(N,1);
potentialClipMassM = zeros(N,1);
clipMassF = zeros(N,1);
clipMassM = zeros(N,1);
clipReconstructedF = zeros(N,1);
clipReconstructedM = zeros(N,1);
clipHazard = zeros(N,1);


totalSF = zeros(numSaved,1);
totalSM = zeros(numSaved,1);

totalS = zeros(numSaved,1);
totalI = zeros(numSaved,1);

totalDeer = zeros(numSaved,1);

totalH = zeros(numSaved,1);

prevalence = zeros(numSaved,1);


%% ============================================================
% 10. GARLICK SUSCEPTIBLE DENSITIES
% ============================================================

S_hatF = SF;

S_hatM = SM;


if any(~isfinite(S_hatF(:))) || ...
   any(~isfinite(S_hatM(:)))

    error( ...
        ['Nonfinite susceptible steady-state density detected. ' ...
         'Check MuFemale, MuMale, CF, and CM.']);

end


%% ============================================================
% 11. LOCAL PHYSICAL-TIME HOMOGENIZED REACTION COEFFICIENTS
% ============================================================
%
% Each 3 km homogenization block receives its own coefficients.
% The coefficients are computed by averaging the COMPLETE
% fine-scale expressions over the corresponding 100 x 100
% LANDFIRE pixels (30 m pixels), then assigning that value to
% the 5 x 5 computational cells (600 m cells) in the block.
%
% This preserves averages of products/ratios; it does NOT replace
% them with products of separately averaged quantities.
%
% The paper's environmental-hazard approximation sigma_F=sigma_M=1
% is used here, as in its simulations.

S_hatFineF = CF ./ MuFemaleFine;
S_hatFineM = CM ./ MuMaleFine;

% Fine-scale expressions appearing inside the local averages.
termAF = (betaFF .* S_hatFineF - omega - phi) ./ MuFemaleFine;
termBFM = betaMF .* S_hatFineF ./ MuMaleFine;
termEF = gammaF .* alphaDM .* S_hatFineF;

termAM = (betaMM .* S_hatFineM - omega - phi) ./ MuMaleFine;
termBMF = betaFM .* S_hatFineM ./ MuFemaleFine;
termEM = gammaM .* alphaDM .* S_hatFineM;

% Average each complete expression over its 3 km block and
% replicate the block average over the associated 5 x 5 model cells.
avgAF  = averageFineExpressionToModelGrid(termAF, size(SF), ParSets);
avgBFM = averageFineExpressionToModelGrid(termBFM,size(SF), ParSets);
avgEF  = averageFineExpressionToModelGrid(termEF, size(SF), ParSets);
avgAM  = averageFineExpressionToModelGrid(termAM, size(SF), ParSets);
avgBMF = averageFineExpressionToModelGrid(termBMF,size(SF), ParSets);
avgEM  = averageFineExpressionToModelGrid(termEM, size(SF), ParSets);

A_F  = mubarF .* avgAF;
B_FM = mubarF .* avgBFM;
E_F  = mubarF .* avgEF;

A_M  = mubarM .* avgAM;
B_MF = mubarM .* avgBMF;
E_M  = mubarM .* avgEM;

% ------------------------------------------------------------
% ENVIRONMENTAL HAZARD COEFFICIENTS
% Garlick et al. Equation (41)
% ------------------------------------------------------------
%
% Convert the homogenized environmental hazard equation
% from rescaled time to physical time (days).
%
% Q_F: Environmental contamination from infected females.
%
% Q_M: Environmental contamination from infected males.
%
% Q_H: Environmental hazard decay.
%
% Both living infected deer and infected carcasses
% contribute to environmental contamination.


Q_F = ...
    (alphaF + omega .* alphaDF) ...
    ./ (alphaDM .* mubarF);


Q_M = ...
    (alphaM + omega .* alphaDM) ...
    ./ (alphaDM .* mubarM);


Q_H = -delta;

% Coefficients are constant within each 3 km block. Store the
% block matrices once; their exponentials are reused every timestep.
homFactor = getHomogenizationFactor(ParSets);
blockRows = ceil(size(SF,1)/homFactor);
blockCols = ceil(size(SF,2)/homFactor);
reactionHalf = cell(blockRows,blockCols);

for br = 1:blockRows
    rr = (br-1)*homFactor + 1 : min(br*homFactor,size(SF,1));
    for bc = 1:blockCols
        cc = (bc-1)*homFactor + 1 : min(bc*homFactor,size(SF,2));
        r0 = rr(1); c0 = cc(1);
        Ablock = [ ...
            A_F(r0,c0),  B_FM(r0,c0), E_F(r0,c0); ...
            B_MF(r0,c0), A_M(r0,c0), E_M(r0,c0); ...
            Q_F(r0,c0),  Q_M(r0,c0), Q_H];
        if any(~isfinite(Ablock(:)))
            error('Nonfinite local reaction matrix in homogenization block (%d,%d).',br,bc);
        end
        reactionHalf{br,bc} = expm(Ablock*(dt/2));
    end
end

% Global summary values are diagnostic only; the simulation uses
% the local block-specific reaction operators above.
A_F_mean = mean(A_F(:),'omitnan');
B_FM_mean = mean(B_FM(:),'omitnan');
E_F_mean = mean(E_F(:),'omitnan');
A_M_mean = mean(A_M(:),'omitnan');
B_MF_mean = mean(B_MF(:),'omitnan');
E_M_mean = mean(E_M(:),'omitnan');
Q_F_mean = mean(Q_F(:),'omitnan');
Q_M_mean = mean(Q_M(:),'omitnan');


%% ============================================================
% 12. DISPLAY LOCAL REACTION COEFFICIENTS
% ============================================================

fprintf('\nLocal reaction-coefficient ranges across the model grid:\n');
fprintf('A_F:  %.8g to %.8g\n',min(A_F(:)),max(A_F(:)));
fprintf('B_FM: %.8g to %.8g\n',min(B_FM(:)),max(B_FM(:)));
fprintf('E_F:  %.8g to %.8g\n',min(E_F(:)),max(E_F(:)));
fprintf('A_M:  %.8g to %.8g\n',min(A_M(:)),max(A_M(:)));
fprintf('B_MF: %.8g to %.8g\n',min(B_MF(:)),max(B_MF(:)));
fprintf('E_M:  %.8g to %.8g\n',min(E_M(:)),max(E_M(:)));
fprintf('Q_F:  %.8g to %.8g\n',min(Q_F(:)),max(Q_F(:)));
fprintf('Q_M:  %.8g to %.8g\n',min(Q_M(:)),max(Q_M(:)));
fprintf('Q_H:  %.8g\n',Q_H);


%% ============================================================
% 13. LOCAL REACTION MATRIX CHECK
% ============================================================

% Check every precomputed local exponential.
for br = 1:blockRows
    for bc = 1:blockCols
        if any(~isfinite(reactionHalf{br,bc}(:)))
            error('Nonfinite reaction exponential in block (%d,%d).',br,bc);
        end
    end
end


%% ============================================================
% 14. LOCAL REACTION OPERATOR READY
% ============================================================

fprintf('Precomputed %d local reaction operators (%d x %d blocks).\n', ...
    numel(reactionHalf),blockRows,blockCols);


%% ============================================================
% 15. SPATIALLY VARYING HOMOGENIZED DIFFUSION COEFFICIENTS
% ============================================================
%
% Physical-time form used here:
%       d_t(cIF) = mubarF(x,y) * Laplacian(cIF) + reactions
%       d_t(cIM) = mubarM(x,y) * Laplacian(cIM) + reactions
%
% The coefficient multiplies the Laplacian. It is NOT placed inside
% the divergence operator. The ADI discretization below preserves
% that distinction and uses the local coefficient at every 600 m cell.

D_F = mubarF;

D_M = mubarM;

if any(~isfinite(D_F(:)) | D_F(:)<=0) || ...
   any(~isfinite(D_M(:)) | D_M(:)<=0)
    error('Local diffusion coefficients must be finite and positive.');
end

fprintf('\n============================================\n');
fprintf(' SPATIALLY VARYING DIFFUSION\n');
fprintf('============================================\n');
fprintf('Female D range: %.8g to %.8g\n',min(D_F(:)),max(D_F(:)));
fprintf('Male D range:   %.8g to %.8g\n',min(D_M(:)),max(D_M(:)));

%% ============================================================
% 16. VARIABLE-COEFFICIENT PEACEMAN-RACHFORD ADI OPERATORS
% ============================================================
%
% Split L = Lx + Ly, where
%       Lx(U) = D(x,y) * d2U/dx2
%       Ly(U) = D(x,y) * d2U/dy2.
%
% One step is:
% (I - dt/2 Lx) U*     = (I + dt/2 Ly) U^n
% (I - dt/2 Ly) U^(n+1)= (I + dt/2 Lx) U*.
%
% Each implicit line matrix is precomputed and factorized once.

adiF = buildVariableADIoperators(D_F,dx,dy,dt,DomainMask);
adiM = buildVariableADIoperators(D_M,dx,dy,dt,DomainMask);

%% ============================================================
% 17. SAVE INITIAL STATE
% ============================================================

saveIndex = 1;


time(saveIndex) = 0;


IFsave(:,:,saveIndex) = ...
    cIF .* RF;

IMsave(:,:,saveIndex) = ...
    cIM .* RM;

Hsave(:,:,saveIndex) = H;


SFsave(:,:,saveIndex) = SF;
SMsave(:,:,saveIndex) = SM;


[ ...
    totalSF(saveIndex), ...
    totalSM(saveIndex), ...
    totalIF(saveIndex), ...
    totalIM(saveIndex), ...
    totalS(saveIndex), ...
    totalI(saveIndex), ...
    totalDeer(saveIndex), ...
    totalH(saveIndex), ...
    prevalence(saveIndex)] = ...
    calculateGarlickTotals( ...
        SF, ...
        SM, ...
        cIF, ...
        cIM, ...
        H, ...
        RF, ...
        RM, ...
        cellArea);

    % Save homogenized infected populations.
    [totalIFhom(saveIndex),totalIMhom(saveIndex)] = ...
        calculateHomogenizedTotals(cIF,cIM,mubarF,mubarM,cellArea);


%% ============================================================
% 18. SIMULATION START
% ============================================================

fprintf('\n');
fprintf('============================================\n');
fprintf(' STARTING GARLICK SIMULATION\n');
fprintf('============================================\n');

fprintf('\nSimulation length: %.2f days\n',T);
fprintf('Time step: %.2f days\n',dt);
if diffusionOnly
    fprintf('Mode: DIFFUSION-ONLY VALIDATION (fixed season)\n');
else
    fprintf('Mode: FULL FIXED-SEASON GARLICK MODEL\n');
end
fprintf('Positivity clipping enabled: %d\n',enablePositivityClipping);

fprintf('\nInitial infected females: %.4f\n',initialIF);
fprintf('Initial infected males:   %.4f\n',initialIM);

fprintf('\n');


%% ============================================================
% 19. SIMULATION LOOP
% ============================================================

for n = 1:N


    %% --------------------------------------------------------
    % REACTION HALF STEP
    % --------------------------------------------------------

    if ~diffusionOnly
        [cIF,cIM,H] = ...
            applyReaction( ...
                cIF, ...
                cIM, ...
                H, ...
                reactionHalf, ...
                homFactor);
    end


    %% --------------------------------------------------------
    % DIFFUSION
    % --------------------------------------------------------

    % Measure weighted mass immediately before diffusion.
    [massFBefore,massMBefore] = ...
        calculateHomogenizedTotals(cIF,cIM,mubarF,mubarM,cellArea);

    cIF = diffuseADIvariable(cIF,D_F,adiF,dx,dy,dt);

    cIM = diffuseADIvariable(cIM,D_M,adiM,dx,dy,dt);

    riverLeakageF(n)=sum(abs(cIF(~DomainMask)./mubarF(~DomainMask)))*cellArea;
    riverLeakageM(n)=sum(abs(cIM(~DomainMask)./mubarM(~DomainMask)))*cellArea;
    if riverLeakageF(n)>0 || riverLeakageM(n)>0, error('River boundary leakage detected.'); end
    % Measure weighted mass before further reaction or clipping.
    [massFAfter,massMAfter] = ...
        calculateHomogenizedTotals(cIF,cIM,mubarF,mubarM,cellArea);

    diffusionMassErrorF(n) = massFAfter - massFBefore;
    diffusionMassErrorM(n) = massMAfter - massMBefore;

    diffusionRelativeErrorF(n) = ...
        abs(diffusionMassErrorF(n)) / max(abs(massFBefore),eps);

    diffusionRelativeErrorM(n) = ...
        abs(diffusionMassErrorM(n)) / max(abs(massMBefore),eps);

    diffusionMinF(n) = min(cIF(:));
    diffusionMinM(n) = min(cIM(:));
    diffusionNegativeCellsF(n) = nnz(cIF < 0);
    diffusionNegativeCellsM(n) = nnz(cIM < 0);


    %% --------------------------------------------------------
    % REACTION HALF STEP
    % --------------------------------------------------------

    if ~diffusionOnly
        [cIF,cIM,H] = ...
            applyReaction( ...
                cIF, ...
                cIM, ...
                H, ...
                reactionHalf, ...
                homFactor);
    end


    %% --------------------------------------------------------
    % POSITIVITY DIAGNOSTICS AND CORRECTION
    % --------------------------------------------------------

    % Reject invalid states before clipping can conceal them.
    if ~isreal(cIF) || ~isreal(cIM) || ~isreal(H) || ...
            any(~isfinite(cIF(:))) || any(~isfinite(cIM(:))) || ...
            any(~isfinite(H(:)))
        error('Invalid numerical state before clipping at t = %.2f days.',n*dt);
    end

    preClipMinF(n) = min(cIF(:));
    preClipMinM(n) = min(cIM(:));
    preClipMinH(n) = min(H(:));
    negativeCellsF(n) = nnz(cIF < 0);
    negativeCellsM(n) = nnz(cIM < 0);
    negativeCellsH(n) = nnz(H < 0);

    correctionF = max(-cIF,0);
    correctionM = max(-cIM,0);
    correctionH = max(-H,0);
    weightedCorrectionF = correctionF ./ mubarF;
    weightedCorrectionM = correctionM ./ mubarM;
    potentialClipMassF(n) = sum(weightedCorrectionF(:))*cellArea;
    potentialClipMassM(n) = sum(weightedCorrectionM(:))*cellArea;

    if enablePositivityClipping
        clipMassF(n) = potentialClipMassF(n);
        clipMassM(n) = potentialClipMassM(n);
        reconstructedCorrectionF = correctionF .* RF;
        reconstructedCorrectionM = correctionM .* RM;
        clipReconstructedF(n) = sum(reconstructedCorrectionF(:))*cellArea;
        clipReconstructedM(n) = sum(reconstructedCorrectionM(:))*cellArea;
        clipHazard(n) = sum(correctionH(:))*cellArea;
        cIF = max(cIF,0);
        cIM = max(cIM,0);
        H = max(H,0);
    end


    %% --------------------------------------------------------
    % NUMERICAL CHECK
    % --------------------------------------------------------

    if any(~isfinite(cIF(:)))

        error( ...
            ['Female infection became Inf/NaN at ' ...
             't = %.2f days.'], ...
             n*dt);

    end


    if any(~isfinite(cIM(:)))

        error( ...
            ['Male infection became Inf/NaN at ' ...
             't = %.2f days.'], ...
             n*dt);

    end


    if any(~isfinite(H(:)))

        error( ...
            ['Environmental hazard became Inf/NaN at ' ...
             't = %.2f days.'], ...
             n*dt);

    end


    %% --------------------------------------------------------
    % SAVE OUTPUT
    % --------------------------------------------------------

    if mod(n,saveEvery) == 0 || n == N

        saveIndex = saveIndex + 1;


        time(saveIndex) = ...
            n*dt;


        IFsave(:,:,saveIndex) = ...
            cIF .* RF;

        IMsave(:,:,saveIndex) = ...
            cIM .* RM;

        Hsave(:,:,saveIndex) = ...
            H;


        SFsave(:,:,saveIndex) = ...
            SF;

        SMsave(:,:,saveIndex) = ...
            SM;


        [ ...
            totalSF(saveIndex), ...
            totalSM(saveIndex), ...
            totalIF(saveIndex), ...
            totalIM(saveIndex), ...
            totalS(saveIndex), ...
            totalI(saveIndex), ...
            totalDeer(saveIndex), ...
            totalH(saveIndex), ...
            prevalence(saveIndex)] = ...
            calculateGarlickTotals( ...
                SF, ...
                SM, ...
                cIF, ...
                cIM, ...
                H, ...
                RF, ...
                RM, ...
                cellArea);

            % Save homogenized infected populations.
            [totalIFhom(saveIndex),totalIMhom(saveIndex)] = ...
                calculateHomogenizedTotals(cIF,cIM,mubarF,mubarM,cellArea);

    end


    %% --------------------------------------------------------
    % PROGRESS
    % --------------------------------------------------------

    if mod(n,max(1,round(N/10))) == 0

        fprintf( ...
            ' %5.1f%% complete\n', ...
            100*n/N);

    end

end


%% ============================================================
% 20. TRIM OUTPUTS
% ============================================================

time = ...
    time(1:saveIndex);


SFsave = ...
    SFsave(:,:,1:saveIndex);

SMsave = ...
    SMsave(:,:,1:saveIndex);


IFsave = ...
    IFsave(:,:,1:saveIndex);

IMsave = ...
    IMsave(:,:,1:saveIndex);

Hsave = ...
    Hsave(:,:,1:saveIndex);


totalSF = ...
    totalSF(1:saveIndex);

totalSM = ...
    totalSM(1:saveIndex);

totalIF = ...
    totalIF(1:saveIndex);

totalIM = ...
    totalIM(1:saveIndex);

totalIFhom = totalIFhom(1:saveIndex);
totalIMhom = totalIMhom(1:saveIndex);


totalS = ...
    totalS(1:saveIndex);

totalI = ...
    totalI(1:saveIndex);

totalDeer = ...
    totalDeer(1:saveIndex);

totalH = ...
    totalH(1:saveIndex);

prevalence = ...
    prevalence(1:saveIndex);


%% ============================================================
% 21. RESULTS STRUCTURE
% ============================================================

results = struct();


results.time = time;


results.SF = SFsave;
results.SM = SMsave;


results.IF = IFsave;
results.IM = IMsave;


% Scaled environmental hazard used by the solver.
results.H = Hsave;

% Physical environmental hazard and scaling metadata.
results.Hphysical = alphaDM .* Hsave;
results.hazardScale = alphaDM;
results.hazardDefinition = ...
    'H = averaged physical environmental hazard / alphaDM';


results.cIF = ...
    IFsave ./ RF;

results.cIM = ...
    IMsave ./ RM;


results.totalSF = totalSF;
results.totalSM = totalSM;


results.totalIF = totalIF;
results.totalIM = totalIM;

% Homogenized population outputs.
results.totalIFhom = totalIFhom;
results.totalIMhom = totalIMhom;
results.totalIhom = totalIFhom + totalIMhom;
results.reconstructionDifferenceF = totalIF - totalIFhom;
results.reconstructionDifferenceM = totalIM - totalIMhom;

% Diffusion-only diagnostics, recorded at every timestep.
results.diagnostics.time = (1:N)' .* dt;
results.diagnostics.diffusionMassErrorF = diffusionMassErrorF;
results.diagnostics.diffusionMassErrorM = diffusionMassErrorM;
results.diagnostics.diffusionRelativeErrorF = diffusionRelativeErrorF;
results.diagnostics.diffusionRelativeErrorM = diffusionRelativeErrorM;
results.diagnostics.diffusionMinF = diffusionMinF;
results.diagnostics.diffusionMinM = diffusionMinM;

% Positivity diagnostic outputs.
results.diagnostics.diffusionNegativeCellsF = diffusionNegativeCellsF;
results.diagnostics.diffusionNegativeCellsM = diffusionNegativeCellsM;
results.diagnostics.negativeCellsF = negativeCellsF;
results.diagnostics.negativeCellsM = negativeCellsM;
results.diagnostics.negativeCellsH = negativeCellsH;
results.diagnostics.preClipMinF = preClipMinF;
results.diagnostics.preClipMinM = preClipMinM;
results.diagnostics.preClipMinH = preClipMinH;
results.diagnostics.potentialClipMassF = potentialClipMassF;
results.diagnostics.potentialClipMassM = potentialClipMassM;
results.diagnostics.clipMassF = clipMassF;
results.diagnostics.clipMassM = clipMassM;
results.diagnostics.clipReconstructedF = clipReconstructedF;
results.diagnostics.clipReconstructedM = clipReconstructedM;
results.diagnostics.clipHazard = clipHazard;
results.diagnostics.cumulativeClipMassF = cumsum(clipMassF);
results.diagnostics.cumulativeClipMassM = cumsum(clipMassM);
results.diagnostics.cumulativeClipReconstructedF = cumsum(clipReconstructedF);
results.diagnostics.cumulativeClipReconstructedM = cumsum(clipReconstructedM);
results.diagnostics.totalClipMassF = sum(clipMassF);
results.diagnostics.totalClipMassM = sum(clipMassM);
results.diagnostics.totalClipMass = sum(clipMassF)+sum(clipMassM);
results.diagnostics.clipHazardPhysical = alphaDM .* clipHazard;
results.diagnostics.negativeStepsF = nnz(negativeCellsF > 0);
results.diagnostics.negativeStepsM = nnz(negativeCellsM > 0);
results.diagnostics.negativeStepsH = nnz(negativeCellsH > 0);


% Cumulative conservation at saved output times.
results.diffusionOnly = diffusionOnly;
results.enablePositivityClipping = enablePositivityClipping;
results.conservationTolerance = conservationTolerance;
if diffusionOnly
    results.diagnostics.cumulativeTime = time;
    results.diagnostics.cumulativeMassErrorF = totalIFhom - totalIFhom(1);
    results.diagnostics.cumulativeMassErrorM = totalIMhom - totalIMhom(1);
    results.diagnostics.cumulativeRelativeErrorF = ...
        abs(results.diagnostics.cumulativeMassErrorF) ./ max(abs(totalIFhom(1)),eps);
    results.diagnostics.cumulativeRelativeErrorM = ...
        abs(results.diagnostics.cumulativeMassErrorM) ./ max(abs(totalIMhom(1)),eps);
    results.diagnostics.maxCumulativeErrorF = max(results.diagnostics.cumulativeRelativeErrorF);
    results.diagnostics.maxCumulativeErrorM = max(results.diagnostics.cumulativeRelativeErrorM);
    results.diagnostics.conservationPassed = N > 0 && ...
        ~enablePositivityClipping && ...
        results.diagnostics.maxCumulativeErrorF <= conservationTolerance && ...
        results.diagnostics.maxCumulativeErrorM <= conservationTolerance && ...
        all(diffusionRelativeErrorF <= conservationTolerance) && ...
        all(diffusionRelativeErrorM <= conservationTolerance);
end



results.totalS = totalS;
results.totalI = totalI;


results.totalDeer = totalDeer;

% Integrated scaled and physical environmental hazard.
results.totalH = totalH;
results.totalHphysical = alphaDM .* totalH;

results.prevalence = prevalence;


results.DomainMask=DomainMask;
results.modelType='Garlick reduced fixed susceptible';
results.diagnostics.activeAreaKm2=nnz(DomainMask)*cellArea;
results.diagnostics.maxPrevalence=max(totalI./max(totalDeer,eps));
if results.diagnostics.maxPrevalence > 0.05
    warning('Garlick low-prevalence approximation may be unreliable: prevalence exceeded 5%% (diagnostic threshold, not a paper parameter).');
end
results.diagnostics.riverLeakageF=riverLeakageF;
results.diagnostics.riverLeakageM=riverLeakageM;
results.RF = RF;
results.RM = RM;
results.finePerModel = finePerModel;
results.fineCellArea = 0.03^2;
results.reconstructionMethod = 'Piecewise constant transformed field divided by 30 m motility';
% Save full-resolution final densities only when explicitly requested.
if isfield(params,'saveFineFinal') && params.saveFineFinal
    results.IFineFinal = reconstructFineDensity(cIF,MuFemaleFine,finePerModel);
    results.IMFineFinal = reconstructFineDensity(cIM,MuMaleFine,finePerModel);
end

results.MuFemale = MuFemale;
results.MuMale = MuMale;


results.mubarFemale = mubarF;
results.mubarMale = mubarM;
results.localReaction.A_F = A_F;
results.localReaction.B_FM = B_FM;
results.localReaction.E_F = E_F;
results.localReaction.A_M = A_M;
results.localReaction.B_MF = B_MF;
results.localReaction.E_M = E_M;
results.localReaction.Q_F = Q_F;
results.localReaction.Q_M = Q_M;
results.localReaction.Q_H = Q_H;
results.season = season;
results.diffusionUsesLocalMubar = true;
results.diffusionCoefficientFemale = D_F;
results.diffusionCoefficientMale = D_M;
results.diffusionDiscretization = 'variable-coefficient PR-ADI for D(x,y)*Laplacian(U)';


results.Mu = Mu;
results.mubar = mubar;


results.Landscape = Landscape;


results.cellArea = cellArea;

results.dx = dx;
results.dy = dy;

results.outputDt = outputDt;


results.CF = CF;
results.CM = CM;


%% ============================================================
% 22. FINAL SUMMARY
% ============================================================

fprintf('\n');
fprintf('============================================\n');
fprintf(' SIMULATION COMPLETE\n');
fprintf('============================================\n');

fprintf('\nFinal populations:\n');

fprintf(' Susceptible females: %.4f\n', ...
    totalSF(end));

fprintf(' Susceptible males:   %.4f\n', ...
    totalSM(end));

fprintf(' Infected females:    %.4f\n', ...
    totalIF(end));

fprintf(' Infected males:      %.4f\n', ...
    totalIM(end));

fprintf('\n Total infected:      %.4f\n', ...
    totalI(end));

fprintf(' Total deer:          %.4f\n', ...
    totalDeer(end));

fprintf(' Final prevalence:    %.6f\n', ...
    prevalence(end));


%% ============================================================
% DIFFUSION CONSERVATION SUMMARY
% ============================================================

if N > 0
    fprintf('\n============================================\n');
    fprintf(' DIFFUSION CONSERVATION DIAGNOSTICS\n');
    fprintf('============================================\n');

    fprintf('\nMaximum absolute mass error:\n');
    fprintf(' Female: %.8e\n',max(abs(diffusionMassErrorF)));
    fprintf(' Male:   %.8e\n',max(abs(diffusionMassErrorM)));

    fprintf('\nMaximum relative mass error:\n');
    fprintf(' Female: %.8e\n',max(diffusionRelativeErrorF));
    fprintf(' Male:   %.8e\n',max(diffusionRelativeErrorM));

    fprintf('\nMinimum transformed density after diffusion:\n');
    fprintf(' Female: %.8e\n',min(diffusionMinF));
    fprintf(' Male:   %.8e\n',min(diffusionMinM));

    fprintf('\nFinal reconstructed populations:\n');
    fprintf(' Female: %.8f\n',totalIF(end));
    fprintf(' Male:   %.8f\n',totalIM(end));

    fprintf('\nFinal homogenized populations:\n');
    fprintf(' Female: %.8f\n',totalIFhom(end));
    fprintf(' Male:   %.8f\n',totalIMhom(end));
end

if diffusionOnly
    fprintf('\n============================================\n');
    fprintf(' DIFFUSION-ONLY VALIDATION RESULTS\n');
    fprintf('============================================\n');
    fprintf('Initial homogenized female/male: %.10f / %.10f\n',totalIFhom(1),totalIMhom(1));
    fprintf('Final homogenized female/male: %.10f / %.10f\n',totalIFhom(end),totalIMhom(end));
    fprintf('Maximum cumulative relative error (female): %.8e\n',results.diagnostics.maxCumulativeErrorF);
    fprintf('Maximum cumulative relative error (male): %.8e\n',results.diagnostics.maxCumulativeErrorM);
    fprintf('Conservation tolerance: %.8e\n',conservationTolerance);
    if enablePositivityClipping || N == 0
        fprintf('VALIDATION INCONCLUSIVE: clipping enabled or no steps.\n');
    elseif results.diagnostics.conservationPassed
        fprintf('CONSERVATION TEST: PASSED\n');
    else
        fprintf('CONSERVATION TEST: FAILED\n');
    end
end



%% ============================================================
% POSITIVITY DIAGNOSTIC SUMMARY
% ============================================================
if N > 0
    fprintf('\n============================================\n');
    fprintf(' POSITIVITY DIAGNOSTICS\n');
    fprintf('============================================\n');
    fprintf('Minimum after diffusion (F/M): %.8e / %.8e\n',min(diffusionMinF),min(diffusionMinM));
    fprintf('Maximum negative cells after diffusion (F/M): %d / %d\n',max(diffusionNegativeCellsF),max(diffusionNegativeCellsM));
    fprintf('Minimum before clipping (F/M/H): %.8e / %.8e / %.8e\n',min(preClipMinF),min(preClipMinM),min(preClipMinH));
    fprintf('Negative timesteps (F/M/H): %d / %d / %d of %d\n',nnz(negativeCellsF>0),nnz(negativeCellsM>0),nnz(negativeCellsH>0),N);
    fprintf('Maximum potential correction (F/M): %.8e / %.8e deer\n',max(potentialClipMassF),max(potentialClipMassM));
    fprintf('Total artificial homogenized population (F/M): %.8e / %.8e deer\n',sum(clipMassF),sum(clipMassM));
    fprintf('Total artificial homogenized population: %.8e deer\n',sum(clipMassF)+sum(clipMassM));
    fprintf('Total artificial reconstructed population (F/M): %.8e / %.8e deer\n',sum(clipReconstructedF),sum(clipReconstructedM));
    fprintf('Integrated physical hazard added: %.8e\n',alphaDM*sum(clipHazard));
    if ~enablePositivityClipping
        fprintf('Clipping disabled: potential corrections only.\n');
    end
end

end


%% ============================================================
% APPLY EXACT REACTION STEP
% ============================================================

function [cIF,cIM,H] = ...
    applyReaction(cIF,cIM,H,reactionHalf,homFactor)

% Apply the precomputed reaction exponential for each 3 km block.
% The same local 3 x 3 matrix acts independently on each 600 m
% cell within that homogenization block.
[nr,nc] = size(cIF);
nbR = ceil(nr/homFactor);
nbC = ceil(nc/homFactor);

for br = 1:nbR
    rr = (br-1)*homFactor + 1 : min(br*homFactor,nr);
    for bc = 1:nbC
        cc = (bc-1)*homFactor + 1 : min(bc*homFactor,nc);
        E = reactionHalf{br,bc};
        oldF = cIF(rr,cc);
        oldM = cIM(rr,cc);
        oldH = H(rr,cc);
        cIF(rr,cc) = E(1,1).*oldF + E(1,2).*oldM + E(1,3).*oldH;
        cIM(rr,cc) = E(2,1).*oldF + E(2,2).*oldM + E(2,3).*oldH;
        H(rr,cc)   = E(3,1).*oldF + E(3,2).*oldM + E(3,3).*oldH;
    end
end

end


%% ============================================================
% AVERAGE FINE-SCALE EXPRESSION TO 600 m MODEL GRID
% ============================================================

function out = averageFineExpressionToModelGrid(fineField,modelSize,ParSets)

% 30 m -> 600 m uses 20 fine pixels per model cell.
% 600 m -> 3 km uses 5 model cells per homogenization block.
% Thus each complete homogenization block contains 100 x 100
% original fine pixels. Partial edge blocks use their available area.

finePerModel = 20;
homFactor = getHomogenizationFactor(ParSets);
nr = modelSize(1);
nc = modelSize(2);
expected = [nr*finePerModel,nc*finePerModel];
if ~isequal(size(fineField),expected)
    error(['Fine-scale field is %d x %d, but expected %d x %d from ' ...
           'the 600 m model grid. Check raster cropping/alignment.'], ...
           size(fineField,1),size(fineField,2),expected(1),expected(2));
end

fineField(~ParSets.DomainMaskFine)=NaN;
out = nan(nr,nc);
nbR = ceil(nr/homFactor);
nbC = ceil(nc/homFactor);
for br = 1:nbR
    mr = (br-1)*homFactor + 1:min(br*homFactor,nr);
    fr = (mr(1)-1)*finePerModel+1 : mr(end)*finePerModel;
    for bc = 1:nbC
        mc = (bc-1)*homFactor + 1:min(bc*homFactor,nc);
        fc = (mc(1)-1)*finePerModel+1 : mc(end)*finePerModel;
        block = fineField(fr,fc);
        valid = isfinite(block);
        if ~any(valid(:))
            value = 0; % entirely inactive block
        else
            value = mean(block(valid));
        end
        out(mr,mc) = value;
    end
end

end


%% ============================================================
% GET HOMOGENIZATION FACTOR
% ============================================================

function factor = getHomogenizationFactor(ParSets)

if isfield(ParSets,'homogenizationFactor')
    factor = ParSets.homogenizationFactor;
else
    factor = 5;
end
if ~isscalar(factor) || ~isfinite(factor) || factor<1 || factor~=round(factor)
    error('ParSets.homogenizationFactor must be a positive integer.');
end

end


%% ============================================================
% BUILD VARIABLE-COEFFICIENT ADI OPERATORS
% ============================================================

function ops = buildVariableADIoperators(D,dx,dy,dt,DomainMask)

[nr,nc] = size(D);
halfDt = dt/2;
ops.Ax = cell(nr,1);
ops.Ay = cell(nc,1);
ops.Lx = cell(nr,1); ops.Ly = cell(nc,1);

% x is the column direction: one implicit system per row.
for i = 1:nr
    Lx = buildMaskedNeumannLaplacian(DomainMask(i,:),dx);
    ops.Lx{i}=Lx;
    Ax = speye(nc) - halfDt*spdiags(D(i,:)',0,nc,nc)*Lx;
    ops.Ax{i} = decomposition(Ax,'lu');
end

% y is the row direction: one implicit system per column.
for j = 1:nc
    Ly = buildMaskedNeumannLaplacian(DomainMask(:,j),dy);
    ops.Ly{j}=Ly;
    Ay = speye(nr) - halfDt*spdiags(D(:,j),0,nr,nr)*Ly;
    ops.Ay{j} = decomposition(Ay,'lu');
end

end


%% ============================================================
% 1-D SECOND-DERIVATIVE MATRIX WITH HOMOGENEOUS NEUMANN BOUNDARIES
% ============================================================

function L = buildMaskedNeumannLaplacian(active,h)
active=logical(active(:)); n=numel(active);
k=find(active(1:end-1)&active(2:end));
L=sparse([k;k+1;k;k+1],[k+1;k;k;k+1], ...
    [ones(numel(k)*2,1);-ones(numel(k)*2,1)],n,n)/h^2;
end

%% ============================================================
% VARIABLE-COEFFICIENT PEACEMAN-RACHFORD ADI DIFFUSION
% ============================================================

function Unew = diffuseADIvariable(U,D,ops,dx,dy,dt)

halfDt = dt/2;
[nr,nc] = size(U);

% First stage: implicit x, explicit y.
LyU = zeros(nr,nc);
for j=1:nc, LyU(:,j)=ops.Ly{j}*U(:,j); end
rhs = U + halfDt*(D.*LyU);
Ustar = zeros(nr,nc);
for i = 1:nr
    Ustar(i,:) = (ops.Ax{i} \ rhs(i,:)')';
end

% Second stage: explicit x, implicit y.
LxUstar = zeros(nr,nc);
for i=1:nr, LxUstar(i,:)=(ops.Lx{i}*Ustar(i,:)')'; end
rhs = Ustar + halfDt*(D.*LxUstar);
Unew = zeros(nr,nc);
for j = 1:nc
    Unew(:,j) = ops.Ay{j} \ rhs(:,j);
end

% Do not clip negative values here: clipping changes the discrete
% diffusion operator and can conceal timestep or splitting errors.


end


function LxU = applyLaplacianX(U,dx)

[~,nc] = size(U);
LxU = zeros(size(U));
if nc == 1
    return;
end

% Cell-centered zero-flux boundary faces.
LxU(:,1) = (U(:,2)-U(:,1))/(dx^2);
LxU(:,nc) = (U(:,nc-1)-U(:,nc))/(dx^2);
if nc > 2
    LxU(:,2:nc-1) = (U(:,1:nc-2)-2*U(:,2:nc-1)+U(:,3:nc))/(dx^2);
end

end


function LyU = applyLaplacianY(U,dy)

[nr,~] = size(U);
LyU = zeros(size(U));
if nr == 1
    return;
end

% Cell-centered zero-flux boundary faces.
LyU(1,:) = (U(2,:)-U(1,:))/(dy^2);
LyU(nr,:) = (U(nr-1,:)-U(nr,:))/(dy^2);
if nr > 2
    LyU(2:nr-1,:) = (U(1:nr-2,:)-2*U(2:nr-1,:)+U(3:nr,:))/(dy^2);
end

end


%% ============================================================
% CALCULATE TOTALS
% ============================================================

function [ ...
    totalSF, ...
    totalSM, ...
    totalIF, ...
    totalIM, ...
    totalS, ...
    totalI, ...
    totalDeer, ...
    totalH, ...
    prevalence] = ...
    calculateGarlickTotals( ...
        SF, ...
        SM, ...
        cIF, ...
        cIM, ...
        H, ...
        RF, ...
        RM, ...
        cellArea)


IF = ...
    cIF .* RF;


IM = ...
    cIM .* RM;


totalSF = ...
    sum(SF(:))*cellArea;


totalSM = ...
    sum(SM(:))*cellArea;


totalIF = ...
    sum(IF(:))*cellArea;


totalIM = ...
    sum(IM(:))*cellArea;


totalS = ...
    totalSF + totalSM;


totalI = ...
    totalIF + totalIM;


totalDeer = ...
    totalS + totalI;


totalH = ...
    sum(H(:))*cellArea;


prevalence = ...
    totalI / (totalDeer + eps);


end

%% Average reciprocal motility within each computational cell
function out = averageFineToModelGrid(fineField,modelSize,finePerModel)
nr = modelSize(1);
nc = modelSize(2);
if ~isequal(size(fineField),[nr*finePerModel,nc*finePerModel])
    error('Fine and computational grids are not aligned.');
end
A = reshape(fineField,finePerModel,nr,finePerModel,nc);
out = reshape(mean(mean(A,1),3),nr,nc);
end

%% Reconstruct full-resolution infected density
function IFine = reconstructFineDensity(cI,MuFine,finePerModel)
cFine = repelem(cI,finePerModel,finePerModel);
if ~isequal(size(cFine),size(MuFine))
    error('Fine-scale reconstruction size mismatch.');
end
IFine = cFine ./ MuFine;
end


%% ============================================================
% CALCULATE HOMOGENIZED INFECTED POPULATIONS
% ============================================================

function [totalIFhom,totalIMhom] = ...
    calculateHomogenizedTotals(cIF,cIM,mubarF,mubarM,cellArea)

    IFhom = cIF ./ mubarF;
    IMhom = cIM ./ mubarM;

    totalIFhom = sum(IFhom(:)) * cellArea;
    totalIMhom = sum(IMhom(:)) * cellArea;

end
