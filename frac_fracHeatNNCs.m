function [G,fracplanes]=frac_fracHeatNNCs(G, fluid)
%% modified from fgridNNCs3D

vol = G.cells.volumes; % total volume
if isfield(G.rock,'poro')
    pv = poreVolume(G,G.rock); % pore volume
else
    pv = G.cells.volumes;
end
sv = vol - pv;

indexnnc = false(numel(G.nnc.type), 1);
for i = 1 : numel(G.nnc.type)
    if G.nnc.type{i, 1} == "fracfrac"
        indexnnc(i) = true;
    end
end
cellsi = G.nnc.cells(indexnnc, :);
nnc_Thr = zeros(size(cellsi,1),1);
for i = 1 : size(cellsi, 1)
    aLdi = G.nnc.aLd(i, :);
    lambdaeff1 = G.rock.lambdaR(cellsi(i, 1)).*sv(cellsi(i, 1))./vol(cellsi(i, 1)) + fluid.lambdaF.*pv(cellsi(i, 1))./vol(cellsi(i, 1));
    lambdaeff2 = G.rock.lambdaR(cellsi(i, 2)).*sv(cellsi(i, 2))./vol(cellsi(i, 2)) + fluid.lambdaF.*pv(cellsi(i, 2))./vol(cellsi(i, 2));
    Thr1=lambdaeff1*aLdi(1);
    Thr2=lambdaeff2*aLdi(2);
    if lambdaeff1 == 0 && lambdaeff2 ==0
        Thr = 0;
    else
        Thr=(Thr1*Thr2)/(Thr1+Thr2);
    end
    nnc_Thr(i)=Thr;
end
G.nnc.transHr = [G.nnc.transHr; nnc_Thr];
G.nnc.transHf = [G.nnc.transHf; zeros(size(nnc_Thr, 1), 1)];