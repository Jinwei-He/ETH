function layer = dividelayersgrid(G, interface)
% Divide cell indices into layers based on given interface coordinates
% 
% PARAMETERS:
%   G       - Grid structure as described by grid_structure.
%
%   interface - Cell array containing coordinate matrices of each interface point,
%               ordered from lower to higher layers. Interface points must be within
%               the reservoir boundaries of G, and their x/y coordinates must match
%               the vertex coordinates of G's grid cells.
%
% RETURNS:
%   layer - Cell array containing indices of cells belonging to each layer,
%           ordered from lower to higher layers. Size is interface size + 1.
%
%% 
% Number of interfaces
n = size(interface,2);
m = n + 1;
% Cell center coordinates in x and y dimensions
horizontalcentroids = G.cells.centroids(1:G.cartDims(1)*G.cartDims(2), [1,2]);
centroidsheight = cell(1, n);
for i = 1 : n
    centroidsheight{1, i} = deal(horizontalcentroids);
end
%% Calculate coordinates of cell centers at each interface
%
lx = G.nodes.coords(2,1) - G.nodes.coords(1,1); % Cell length in x-direction
ly = G.nodes.coords(G.cartDims(1)+2,2) - G.nodes.coords(1,2); % Cell length in y-direction
index = [];
for i = 1 : length(horizontalcentroids)
    nodes = [horizontalcentroids(i, 1)-lx/2, horizontalcentroids(i, 2)-ly/2;
             horizontalcentroids(i, 1)+lx/2, horizontalcentroids(i, 2)-ly/2;
             horizontalcentroids(i, 1)-lx/2, horizontalcentroids(i, 2)+ly/2;
             horizontalcentroids(i, 1)+lx/2, horizontalcentroids(i, 2)+ly/2];
    for j = 1 : n
        for k = 1 : 4
            index(k, :) = find(ismember(interface{1, j}(:, [1, 2]), nodes(k, :), 'rows'));
        end
        centroidsheight{1, j}(i,3) = round(sum(interface{1, j}(index, 3), 1) / 4, 0);
    end
end
%% 确定单元格序号
centroids = G.cells.centroids;
layer=cell(1,m);
for i = 1 : length(centroidsheight{1, 1})
    nodes = centroidsheight{1, 1}(i, [1, 2]);
    index = find(ismember(centroids(:, [1, 2]), nodes, 'rows'));
    for j = 1 : length(index)
        isassigned = false;
        if centroids(index(j),3) > centroidsheight{1, 1}(i, 3)
            layer{1, 1} = [layer{1, 1}; index(j)];
            continue;
        end 
        for k = 2 : m-2
            if centroids(index(j),3) > centroidsheight{1, k}(i, 3) && centroids(index(j),3) <= centroidsheight{1, k-1}(i, 3)
                layer{1, k} = [layer{1, k}; index(j)];
                isassigned = true;
                continue;
            end
        end
        if isassigned
            continue;
        end
        if centroids(index(j),3) < centroidsheight{1, n}(i, 3)
            layer{1, m} = [layer{1, m}; index(j)];
        else
            layer{1, m-1} = [layer{1, m-1}; index(j)];
        end
    end
end 