%Function to generate the binary masks for all possible phenotypes for Ultivue Kits

% INPUT:
% DAPI_mask: Binary image will all nuclei
% binary_channels: 4 channel image in cell format. We store the 4 phenotype channels
% for each kit. binary_channels{k} is kth phenotype channel.
% kit_name: name of the kit to define the phenotype_name. 'pdl1','pd1','tact'

% OUTPUT [31x1 vectors]
% phenotype_name: List of phenotype names uses get_phenotype_name() and
% adds 31st name as 'All_nuclei'
% phenotype_binary_mask: Binary mask for each phenotype mask
% phenotype_count: Number of cells in each  phenotype.

% Note: 
% computing 'phenotype_count' is slow when compared to computing
% 'phenotype_binary_mask' and 'phenotype_name'.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [phenotype_name,phenotype_binary_mask, phenotype_count] = compute_phenotype_with_masks(DAPI_mask, binary_channels, kit_name)



    %Name of each phenotype according to kit
    phenotype_name = get_phenotype_name(kit_name);
    phenotype_name{31} ='All_Nuclei';
    
    %Define phenotypes in binary
    %Inclusive single +ve
    phenotype_binary_mask{1} = binary_channels{1}; %First phenotype channel;
    phenotype_binary_mask{2} = binary_channels{2}; %Second phenotype channel;
    phenotype_binary_mask{3} = binary_channels{3}; %Third phenotype channel;
    phenotype_binary_mask{4} = binary_channels{4}; %Fourth phenotype channel;
    
    %Inclusive double +ve
    phenotype_binary_mask{5} = and(binary_channels{1},binary_channels{2});     
    phenotype_binary_mask{6} = and(binary_channels{1},binary_channels{3}); 
    phenotype_binary_mask{7} = and(binary_channels{1},binary_channels{4});
    phenotype_binary_mask{8} = and(binary_channels{2},binary_channels{3});
    phenotype_binary_mask{9} = and(binary_channels{2},binary_channels{4});
    phenotype_binary_mask{10} = and(binary_channels{3},binary_channels{4});
    
    %Inclusive triple +ve
    phenotype_binary_mask{11} = and(phenotype_binary_mask{5},binary_channels{3});
    phenotype_binary_mask{12} = and(phenotype_binary_mask{5},binary_channels{4});
    phenotype_binary_mask{13} = and(phenotype_binary_mask{8},binary_channels{4});
    phenotype_binary_mask{14} = and(phenotype_binary_mask{6},binary_channels{4});
    
    %Inclusive quadrauple +ve
    phenotype_binary_mask{15} = and(phenotype_binary_mask{5},phenotype_binary_mask{10});
    
    %Exclusive single +ve
    phenotype_binary_mask{16} = and(phenotype_binary_mask{1},~(or(binary_channels{2},or(binary_channels{3},binary_channels{4}))));
    phenotype_binary_mask{17} = and(phenotype_binary_mask{2},~(or(binary_channels{1},or(binary_channels{3},binary_channels{4}))));
    phenotype_binary_mask{18} = and(phenotype_binary_mask{3},~(or(binary_channels{1},or(binary_channels{2},binary_channels{4}))));
    phenotype_binary_mask{19} = and(phenotype_binary_mask{4},~(or(binary_channels{1},or(binary_channels{2},binary_channels{3}))));
    
    %Exclusive double +ve
    phenotype_binary_mask{20} = and(phenotype_binary_mask{5},~(or(binary_channels{3},binary_channels{4})));
    phenotype_binary_mask{21} = and(phenotype_binary_mask{6},~(or(binary_channels{2},binary_channels{4})));
    phenotype_binary_mask{22} = and(phenotype_binary_mask{7},~(or(binary_channels{2},binary_channels{3})));
    phenotype_binary_mask{23} = and(phenotype_binary_mask{8},~(or(binary_channels{1},binary_channels{4})));
    phenotype_binary_mask{24} = and(phenotype_binary_mask{9},~(or(binary_channels{1},binary_channels{3})));
    phenotype_binary_mask{25} = and(phenotype_binary_mask{10},~(or(binary_channels{1},binary_channels{2})));
    
    %Exclusive triple +ve   
    phenotype_binary_mask{26} = and(phenotype_binary_mask{11},~(binary_channels{4}));       
    phenotype_binary_mask{27} = and(phenotype_binary_mask{12},~(binary_channels{3}));       
    phenotype_binary_mask{28} = and(phenotype_binary_mask{13},~(binary_channels{1}));       
    phenotype_binary_mask{29} = and(phenotype_binary_mask{14},~(binary_channels{2}));
    
    %All Negative cells 
    phenotype_binary_mask{30} = and(DAPI_mask,~(or(binary_channels{1},(or(binary_channels{2},or(binary_channels{3},binary_channels{4}))))));
    
    %All nuclei
    phenotype_binary_mask{31} = DAPI_mask; 
    
    %Count the cells in each phenotype binary
    %This step is slower that above steps in this function
    phenotype_count =zeros(31,1);
    for index=1:31
        CC = bwconncomp(phenotype_binary_mask{index});
        phenotype_count(index) =CC.NumObjects;
    end
    phenotype_count = phenotype_count';
    
    
end
