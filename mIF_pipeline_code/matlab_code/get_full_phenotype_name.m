function full_phenotype_name = get_full_phenotype_name( phenotype_name,kit_name)
    full_phenotype_name = phenotype_name;
    switch lower(kit_name)

        case {'pd-l1','pdl1'}
            switch  phenotype_name
                case 'CD8_positive_Exclusive' %PDL1 Kit
                    full_phenotype_name = strcat(phenotype_name,'_Cytotoxic_T_Cell_and_NK_Cell');
                case 'CD68_positive_Exclusive' %PDL1 Kit
                    full_phenotype_name = strcat(phenotype_name,'_Macrophage_and_Mononcyte');
                case 'PDL1_positive_Exclusive' %PDL1 Kit
                    full_phenotype_name = strcat(phenotype_name,'_Checkpoint_Expression');
                case 'panCK_positive_Exclusive' %PDL1 Kit
                    full_phenotype_name = strcat('panCK/SOX10_positive_Exclusive_Carcinoma(panCK)_or_Melanoma(SOX10)');
                case 'CD68_PDL1_positive_Exclusive_Pro_Tumor_Macrophage' %PDL1 Kit Pro_Tumor_Macrophage
                    %nothing
                case 'PDL1_panCK_positive_Exclusive_Immune_Evading_Carcinoma' %PDL1 Kit Immune_Evading_Carcinoma
                    %nothing
            end
        case {'pd-1','pd1'}
            switch  phenotype_name
                case 'CD45RO_positive_Exclusive' %PD1 Kit
                    full_phenotype_name = strcat(phenotype_name,'_Memory_Cell');
                case 'PD1_positive_Exclusive' %PD1 Kit
                    full_phenotype_name = strcat(phenotype_name,'_Exhausted_Cell');
                case 'CD3_positive_Exclusive' %PD1 Kit
                    full_phenotype_name = strcat(phenotype_name,'_T_Cell');
                case 'panCK_positive_Exclusive' %PD1 Kit
                    full_phenotype_name = strcat('panCK/SOX10_positive_Exclusive_Carcinoma(panCK)_or_Melanoma(SOX10)');
                case 'CD45RO_PD1_positive_Exclusive_Exhausted_Memory_Cell'%PD1 Kit Exhausted_Memory_Cell
                    %nothing
                case 'CD45RO_CD3_positive_Exclusive_Memory_T_Cell' %PD1 Kit Memory_T_Cell
                    %nothing
                case 'PD1_CD3_positive_Exclusive_Exhausted_T_Cell' %PD1 Kit Exhausted_T_Cell
                    %nothing
                case 'CD45RO_PD1_CD3_positive_Exclusive_Exhausted_Memory_T_Cell'%PD1 Kit Exhausted_Memory_T_Cell
                    %nothing
            end
        case {'t-act','tact'}
            switch  phenotype_name
                case 'Ki67_positive_Exclusive' %Tact Kit
                    full_phenotype_name = strcat(phenotype_name,'_Proliferating_Cell');
                case 'GranzymeB_positive_Exclusive' %Tact Kit
                    full_phenotype_name = strcat(phenotype_name,'_Cytotoxic_Immune_Cell');
                case 'CD3_positive_Exclusive' %Tact Kit
                    full_phenotype_name = strcat(phenotype_name,'_T_Cell');
                case 'panCK_positive_Exclusive' %Tact Kit
                    full_phenotype_name = strcat('panCK/SOX10_positive_Exclusive_Carcinoma(panCK)_or_Melanoma(SOX10)');
                case 'Ki67_GranzymeB_positive_Exclusive_Activated_Cytotoxic_Lymphocyte'%Tact Kit Activated_Cytotoxic_Lymphocyte
                    %nothing
                case 'Ki67_CD3_positive_Exclusive_Activated_T_Cell' %Tact Kit Activated_T_Cell
                    %nothing
                case  'Ki67_panCK_positive_Exclusive_Proliferative_Tumor_Index' %Tact Kit Proliferative_Tumor_Index
                    %nothing
                case 'GranzymeB_CD3_positive_Exclusive_Cytotoxic_T_Cell'  %Tact Kit Cytotoxic_T_Cell
                    %nothing
                case  'Ki67_GranzymeB_CD3_positive_Exclusive_Activated_Cytotoxic_T_Cell' %Tact Kit Activated_Cytotoxic_T_Cell
                    %nothing
            end
        otherwise
            fprintf('Kit:%s not defined\n',kit_name);
            return
    end
    
    full_phenotype_name = strrep(full_phenotype_name,'Exclusive_','Exclusive:_');
    
    

end
