function G = addThermalFracProps(G, fracplanes, varargin)

    Watt = joule/second;
    default = [2*Watt/(meter*Kelvin), 2700*kilogram/meter^3, 1000*joule/(kilogram*Kelvin), 1];
    opt = struct('lambdaFrac', default(1), ... % Thermal conductivity
                 'rhoFrac'   , default(2), ... % Density
                 'CpFrac'    , default(3), ... % Specific heat capacity
                 'tau'       , default(4));    % Tortuosity
    opt = merge_options(opt, varargin{:});
    props = {'lambdaFrac', 'rhoFrac', 'CpFrac', 'tau'};
    propsR = {'lambdaR', 'rhoR', 'CpR', 'tau'}; 
    for i = 1 : 4
        fieldname=props{i};
        fieldnameR=propsR{i};
        if numel(opt.(fieldname))==1
            for j = 1 : numel(fieldnames(G.FracGrid))
                fracplanes(j).(fieldname) = opt.(fieldname);
                fracname = ['Frac',num2str(j)];
                G.FracGrid.(fracname).rock.(fieldname) = repmat(opt.(fieldname), G.FracGrid.(fracname).cells.num, 1);
            end
            G.rock.(fieldnameR)(G.Matrix.cells.num+1:G.cells.num) = repmat(opt.(fieldname), G.cells.num-G.Matrix.cells.num, 1);
        elseif numel(opt.(fieldname))==numel(fieldnames(G.FracGrid))
            for j = 1 : numel(fieldnames(G.FracGrid))
                fracplanes(j).(fieldname) = opt.(fieldname)(j);
                fracname = ['Frac',num2str(j)];
                G.FracGrid.(fracname).rock.(fieldname) = repmat(opt.(fieldname)(j), G.FracGrid.(fracname).cells.num, 1);
                G.rock.(fieldnameR)(G.FracGrid.(fracname).cells.start:(G.FracGrid.(fracname).cells.start+G.FracGrid.(fracname).cells.num-1)) = G.FracGrid.(fracname).rock.(fieldname);
            end
        else
            error(['Input ',fieldname,'must equal 1 or fracture number; otherwise use default value: ',num2str(default(i))]);
        end
    end
end