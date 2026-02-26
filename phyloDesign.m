clear; 

% initData = importdata('dnadata_project2.xlsx');
load dnadna.mat

numalign = length(dnadna);

dnaData = cell(1, numalign);
for i=1:numalign
    dnaData{i} = dnadna{i};
end

gP = 1;   % gP = Gap penalty = can adjust 
n = length(dnaData);   % Number of sequences
scoreMatrix = zeros(n);

for i=1:n   % Outer loop: rows 
    for j=1:n  % Inner loop: columns
        
        string1 = char(dnaData{i});
        string2 = char(dnaData{j});

        bestScore = computeBest(string1,string2,gP);
        scoreMatrix(i,j) = bestScore;

    end
end
%%
nodes = num2cell(1:numalign);
nodeCounter = 0;
distMatrix = scoreMatrix;

animalNames = ["Human", "Mouse", "Chicken", "Lizard", ...
               "Turtle", "Ferret", "African Clawed Frog", "American Alligator", "Platypus", ...
               "Opossum", "Dog", "Cow", "Zebrafish", "Turtle", ...
               "Ostrich", "Chimpanzee"];

% animalNames = ["1", "2", "3", "4", "5", ...
%                "6", "7", "8", "9", "10"];

while length(nodes)>2
    n = size(distMatrix, 1);
    distMatrix

    [u, v] = findBestPair(distMatrix);
    idxs_to_remove = sort([u, v], 'descend');
    nodeCounter = nodeCounter + 1;
    
    newNode.name = ['r', num2str(nodeCounter)];
    newNode.children = {nodes{u}, nodes{v}};

    dist_to_new = zeros(1, n);
    for w = 1:n
        dist_to_new(w) = 0.5 * (distMatrix(u, w) + distMatrix(v, w));
    end

    distMatrix(n+1, :) = dist_to_new;
    distMatrix(:, n+1) = [dist_to_new, 0]';

    distMatrix(idxs_to_remove, :) = []; % remove row
    distMatrix(:, idxs_to_remove) = []; % remove column
    
    nodes(idxs_to_remove) = [];      % remove the two nodes just paired
    nodes{end+1} = newNode;

    disp(printTree(nodes))
end

nodeCounter = nodeCounter + 1;
rootNode.name = ['r', num2str(nodeCounter)];
rootNode.children = {nodes{1}, nodes{2}};

latexO = generateLatexForest(rootNode, animalNames);
disp(latexO)







function str = printTree(node)
    if isnumeric(node)
        % If it's a leaf (a number), just convert it to a string
        str = num2str(node);
    elseif isstruct(node)
        % If it's a struct (an r_i node), process its two children
        % node.children{1} is the left side, node.children{2} is the right
        child1Str = printTree(node.children{1});
        child2Str = printTree(node.children{2});
        
        % Wrap them in parentheses to create the nested look
        str = ['(', child1Str, ',', child2Str, ')'];
    elseif iscell(node)
        % Fallback for the old cell-only format just in case
        str = ['(', printTree(node{1}), ',', printTree(node{2}), ')'];
    else
        str = '';
    end
end

function [idx1, idx2] = findBestPair(distMatrix)
    tempMatrix = distMatrix;
    tempMatrix(logical(eye(size(tempMatrix)))) = inf;
    
    [~, linearIdx] = min(tempMatrix(:));
    
    [idx1, idx2] = ind2sub(size(tempMatrix), linearIdx);
end

function str = generateLatexForest(node, animalNames)
    if isnumeric(node)
        name = animalNames{node};
        str = sprintf('[%s, fill=green!20]', name);
        
    elseif isstruct(node)
        c1 = generateLatexForest(node.children{1}, animalNames);
        c2 = generateLatexForest(node.children{2}, animalNames);
        
        str = sprintf('[%s, fill=blue!20 %s %s]', node.name, c1, c2);

    else iscell(node)
        str = generateLatexForest(node{1}, animalNames);
    end

end








