%Function to generate the names of the binary masks for all possible 30 phenotypes
% INPUT:
% kit_name: Name of the kit to define the phenotype_name. 'pdl1','pd1','tact'

% OUTPUT [30x1 vector]
% phenotype_name: List of phenotype names according to all possible Inclusive and
% corresponding Exclusive combinations

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function phenotype_name = get_phenotype_name(kit_name)

    %Define phenotype list in cell format according to kit_name

    switch lower(kit_name)
        
        case {'pd-l1','pdl1'}
            phenotype_name{1} ='CD8_positive_Inclusive';
            phenotype_name{2} ='CD68_positive_Inclusive';
            phenotype_name{3} ='PDL1_positive_Inclusive';
            phenotype_name{4} ='panCK_positive_Inclusive';
            phenotype_name{5} ='CD8_CD68_positive_Inclusive';
            phenotype_name{6} ='CD8_PDL1_positive_Inclusive';
            phenotype_name{7}= 'CD8_panCK_positive_Inclusive';
            phenotype_name{8}= 'CD68_PDL1_positive_Inclusive';
            phenotype_name{9}= 'CD68_panCK_positive_Inclusive';
            phenotype_name{10}= 'PDL1_panCK_positive_Inclusive';
            phenotype_name{11}= 'CD8_CD68_PDL1_positive_Inclusive';
            phenotype_name{12}= 'CD8_CD68_panCK_positive_Inclusive';
            phenotype_name{13}= 'CD68_PDL1_panCK_positive_Inclusive';
            phenotype_name{14}= 'CD8_PDL1_panCK_positive_Inclusive';
            phenotype_name{15}= 'CD8_CD68_PDL1_panCK_positive_Inclusive';
            phenotype_name{16} ='CD8_positive_Exclusive'; %PDL1 Kit
            phenotype_name{17} ='CD68_positive_Exclusive'; %PDL1 Kit
            phenotype_name{18} ='PDL1_positive_Exclusive'; %PDL1 Kit
            phenotype_name{19} ='panCK_positive_Exclusive'; %PDL1 Kit
            phenotype_name{20} ='CD8_CD68_positive_Exclusive';
            phenotype_name{21} ='CD8_PDL1_positive_Exclusive';
            phenotype_name{22}= 'CD8_panCK_positive_Exclusive';
            phenotype_name{23}= 'CD68_PDL1_positive_Exclusive_Pro_Tumor_Macrophage'; %PDL1 Kit Pro_Tumor_Macrophage
            phenotype_name{24}= 'CD68_panCK_positive_Exclusive';
            phenotype_name{25}= 'PDL1_panCK_positive_Exclusive_Immune_Evading_Carcinoma'; %PDL1 Kit Immune_Evading_Carcinoma
            phenotype_name{26}= 'CD8_CD68_PDL1_positive_Exclusive';
            phenotype_name{27}= 'CD8_CD68_panCK_positive_Exclusive';
            phenotype_name{28}= 'CD68_PDL1_panCK_positive_Exclusive';
            phenotype_name{29}= 'CD8_PDL1_panCK_positive_Exclusive';

        case {'pd-1','pd1'}
            phenotype_name{1} ='CD45RO_positive_Inclusive';
            phenotype_name{2} ='PD1_positive_Inclusive';
            phenotype_name{3} ='CD3_positive_Inclusive';
            phenotype_name{4} ='panCK_positive_Inclusive';
            phenotype_name{5} ='CD45RO_PD1_positive_Inclusive';
            phenotype_name{6} ='CD45RO_CD3_positive_Inclusive';
            phenotype_name{7}= 'CD45RO_panCK_positive_Inclusive';
            phenotype_name{8}= 'PD1_CD3_positive_Inclusive';
            phenotype_name{9}= 'PD1_panCK_positive_Inclusive';
            phenotype_name{10}= 'CD3_panCK_positive_Inclusive';
            phenotype_name{11}= 'CD45RO_PD1_CD3_positive_Inclusive';
            phenotype_name{12}= 'CD45RO_PD1_panCK_positive_Inclusive';
            phenotype_name{13}= 'PD1_CD3_panCK_positive_Inclusive';
            phenotype_name{14}= 'CD45RO_CD3_panCK_positive_Inclusive';
            phenotype_name{15}= 'CD45RO_PD1_CD3_panCK_positive_Inclusive';
            phenotype_name{16} ='CD45RO_positive_Exclusive'; %PD1 Kit
            phenotype_name{17} ='PD1_positive_Exclusive'; %PD1 Kit
            phenotype_name{18} ='CD3_positive_Exclusive'; %PD1 Kit
            phenotype_name{19} ='panCK_positive_Exclusive'; %PD1 Kit
            phenotype_name{20} ='CD45RO_PD1_positive_Exclusive_Exhausted_Memory_Cell';%PD1 Kit Exhausted_Memory_Cell
            phenotype_name{21} ='CD45RO_CD3_positive_Exclusive_Memory_T_Cell'; %PD1 Kit Memory_T_Cell
            phenotype_name{22}= 'CD45RO_panCK_positive_Exclusive';
            phenotype_name{23}= 'PD1_CD3_positive_Exclusive_Exhausted_T_Cell'; %PD1 Kit Exhausted_T_Cell
            phenotype_name{24}= 'PD1_panCK_positive_Exclusive';
            phenotype_name{25}= 'CD3_panCK_positive_Exclusive'; 
            phenotype_name{26}= 'CD45RO_PD1_CD3_positive_Exclusive_Exhausted_Memory_T_Cell';%PD1 Kit Exhausted_Memory_T_Cell
            phenotype_name{27}= 'CD45RO_PD1_panCK_positive_Exclusive';
            phenotype_name{28}= 'PD1_CD3_panCK_positive_Exclusive';
            phenotype_name{29}= 'CD45RO_CD3_panCK_positive_Exclusive';

        case {'t-act','tact'}
            phenotype_name{1} ='Ki67_positive_Inclusive';
            phenotype_name{2} ='GranzymeB_positive_Inclusive';
            phenotype_name{3} ='CD3_positive_Inclusive';
            phenotype_name{4} ='panCK_positive_Inclusive';
            phenotype_name{5} ='Ki67_GranzymeB_positive_Inclusive';
            phenotype_name{6} ='Ki67_CD3_positive_Inclusive';
            phenotype_name{7}= 'Ki67_panCK_positive_Inclusive';
            phenotype_name{8}= 'GranzymeB_CD3_positive_Inclusive';
            phenotype_name{9}= 'GranzymeB_panCK_positive_Inclusive';
            phenotype_name{10}= 'CD3_panCK_positive_Inclusive';
            phenotype_name{11}= 'Ki67_GranzymeB_CD3_positive_Inclusive';
            phenotype_name{12}= 'Ki67_GranzymeB_panCK_positive_Inclusive';
            phenotype_name{13}= 'GranzymeB_CD3_panCK_positive_Inclusive';
            phenotype_name{14}= 'Ki67_CD3_panCK_positive_Inclusive';
            phenotype_name{15}= 'Ki67_GranzymeB_CD3_panCK_positive_Inclusive';
            phenotype_name{16} ='Ki67_positive_Exclusive'; %Tact Kit
            phenotype_name{17} ='GranzymeB_positive_Exclusive'; %Tact Kit
            phenotype_name{18} ='CD3_positive_Exclusive'; %Tact Kit
            phenotype_name{19} ='panCK_positive_Exclusive'; %Tact Kit
            phenotype_name{20} ='Ki67_GranzymeB_positive_Exclusive_Activated_Cytotoxic_Lymphocyte';%Tact Kit Activated_Cytotoxic_Lymphocyte
            phenotype_name{21} ='Ki67_CD3_positive_Exclusive_Activated_T_Cell'; %Tact Kit Activated_T_Cell
            phenotype_name{22}= 'Ki67_panCK_positive_Exclusive_Proliferative_Tumor_Index'; %Tact Kit Proliferative_Tumor_Index
            phenotype_name{23}= 'GranzymeB_CD3_positive_Exclusive_Cytotoxic_T_Cell';  %Tact Kit Cytotoxic_T_Cell
            phenotype_name{24}= 'GranzymeB_panCK_positive_Exclusive';
            phenotype_name{25}= 'CD3_panCK_positive_Exclusive';
            phenotype_name{26}= 'Ki67_GranzymeB_CD3_positive_Exclusive_Activated_Cytotoxic_T_Cell'; %Tact Kit Activated_Cytotoxic_T_Cell
            phenotype_name{27}= 'Ki67_GranzymeB_panCK_positive_Exclusive';
            phenotype_name{28}= 'GranzymeB_CD3_panCK_positive_Exclusive';
            phenotype_name{29}= 'Ki67_CD3_panCK_positive_Exclusive';
            
        otherwise
            fprintf('Kit:%s not defined\n',kit_name);
            return
    end
    phenotype_name{30} ='Negative_Nuclei';

end
