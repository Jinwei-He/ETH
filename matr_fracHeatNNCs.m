function G=matr_fracHeatNNCs(G,tol,fluid,weighted)
%% from fracturematrixNNC3D

vol = G.cells.volumes; % total volume
Gmat = G.Matrix;
FracGrid = G.FracGrid;

% Construct nnc field if not done before
if ~isfield(G.nnc,'transHr')
    G.nnc.transHr=[];
end

if isfield(G.rock,'poro')
    pv = poreVolume(G,G.rock);
else
    pv = G.cells.volumes;
end

G.nnc.transHf = [];

for i=1:numel(fieldnames(FracGrid)) % loop through every fracture
    fieldname=['Frac',num2str(i)]; 
    F=FracGrid.(fieldname);
    
    % Detect NNCs
    % CI = Amf/<dmf>
    [cellsi,CIi,~,~]=fracmatnnc(F,Gmat,tol);
    
% total heat transmissibility, weighted by volume, similar to geothermalModel
    lambdaR = G.rock.lambdaR.*(vol - pv)./vol + repmat(fluid.lambdaF, G.cells.num, 1).*pv./vol;

    % Compute NNC Transmissibilities  
    % cellsi has two columns (containing indices of matrix and fracture cells)
    if weighted
        w1 = vol(cellsi(:,1))./lambdaR(cellsi(:,1)); % matrix cell
        w2 = vol(cellsi(:,2))./lambdaR(cellsi(:,2)); % fracture cell
        wt = vol(cellsi(:,1))+vol(cellsi(:,2));
        Ti = CIi.*(wt./(w1+w2));
    else
        w1 = 1./lambdaR(cellsi(:,1));
        w2 = 1./lambdaR(cellsi(:,2));
        wt = 2;
        Ti = CIi.*(wt./(w1+w2));
    end

    % Adjust Ti for surface area. Ti was previously calculated using
    % frac-mat intersection area. For fractures within a cell, surface area
    % is 2*intersection. For fractures on a cell face, surface area is
    % equal to intersection area. Refer to Tene et al. (2017) pEDFM.
    Ti = adjustT(Ti, cellsi);
    
    % Append data to existing nnc information
    G.nnc.transHr=[G.nnc.transHr;Ti];  
    G.nnc.transHf=[G.nnc.transHf;zeros(numel(Ti),1)]; 
end