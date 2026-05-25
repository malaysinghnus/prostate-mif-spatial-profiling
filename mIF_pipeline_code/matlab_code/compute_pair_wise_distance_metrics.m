%Function to compute pair wise distance metrics for given phenotype pair
%INPUT:
% phenotype_1_centroids: list of centroids in phenotype 1. Individual centroids are in double format
% phenotype_2_centroids: list of centroids in phenotype 2. Individual centroids are in double format
% phenotype_1_centroid_count: Count of centroids in phenotype 1.
% phenotype_2_centroid_count: Count of centroids in phenotype 2.
% phenotype_1_name: Name of phenotype 1.
% phenotype_2_name: Name of phenotype 2.
% radius: Neighbourhood radius in pixels
%OUTPUT
% phenotype_spatial_pair_distance_metric: struct with following data
% 
%     phenotype_spatial_pair_distance_metric.phenotype_1_name = phenotype_1_name;
%     phenotype_spatial_pair_distance_metric.phenotype_2_name = phenotype_2_name;
%     phenotype_spatial_pair_distance_metric.phenotype_1_centroid_count = phenotype_1_centroid_count;
%     phenotype_spatial_pair_distance_metric.phenotype_2_centroid_count = phenotype_2_centroid_count;
%     phenotype_spatial_pair_distance_metric.radius = radius;
% 
%     phenotype_spatial_pair_distance_metric.pair_distance_size =pair_distance_size;
%     phenotype_spatial_pair_distance_metric.pair_distance_mean =pair_distance_mean;
%     phenotype_spatial_pair_distance_metric.pair_distance_std =pair_distance_std;
%     phenotype_spatial_pair_distance_metric.pair_distance_std_err =pair_distance_std_err;
%     phenotype_spatial_pair_distance_metric.pair_distance_min =pair_distance_min;
%     phenotype_spatial_pair_distance_metric.pair_distance_max =pair_distance_max;
%     phenotype_spatial_pair_distance_metric.pair_distance_median =pair_distance_median;
%     phenotype_spatial_pair_distance_metric.pair_distance_mode =pair_distance_mode;
% 
%     phenotype_spatial_pair_distance_metric.non_zero_neighbour_count = non_zero_neighbour_count;
%     phenotype_spatial_pair_distance_metric.zero_neighbour_count =   zero_neighbour_count;

% %Steps
% 1) Reference phenotype is always phenotype 1
% 2) For all cells in phenotype 1, the neighbourhood statistics are computed within radius of 'radius' pixels
%     a)  neighbourhood count
%     b) nearest neighbour distance
%     c) farthest neighbour distance
%     d) mean neighbour distance
%     e) median neighbour distance
%     f) mode neighbour distance
%     g) std  neighbour distance
%     h) std_err  neighbour distance
% 3) Save individual values computed in  a)-h) for given cell for all cells in phenotype 1

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function phenotype_spatial_pair_distance_metric = compute_pair_wise_distance_metrics(phenotype_1_centroids,phenotype_2_centroids,phenotype_1_centroid_count,phenotype_2_centroid_count,phenotype_1_name,phenotype_2_name,radius)

    tStart_pair_wise =tic;
    fprintf('Phenotype 1: %s, count =%d\n',phenotype_1_name,phenotype_1_centroid_count);
    fprintf('Phenotype 2: %s, count =%d\n',phenotype_2_name,phenotype_2_centroid_count);
    fprintf('Radius: %d.\n',radius);
    fprintf('Reference phenotype is  %s.\n',phenotype_1_name);

    phenotype_spatial_pair_distance_metric.phenotype_1_name = phenotype_1_name;
    phenotype_spatial_pair_distance_metric.phenotype_2_name = phenotype_2_name;
    phenotype_spatial_pair_distance_metric.phenotype_1_centroid_count = phenotype_1_centroid_count;
    phenotype_spatial_pair_distance_metric.phenotype_2_centroid_count = phenotype_2_centroid_count;
    phenotype_spatial_pair_distance_metric.radius = radius;


    %400 pixels is ~200 micron (um). More than 200 micron is too far. tunable
%     square_edge_use=radius/sqrt(2.0);


    zero_neighbour_count = 0;
    non_zero_neighbour_count=0;
    pair_distance_size =[];
    pair_distance_mean =[];
    pair_distance_std =[];
    pair_distance_std_err =[];
    pair_distance_min =[];
    pair_distance_max =[];
    pair_distance_median =[];
    pair_distance_mode =[];



    for index_1_centroid = 1:phenotype_1_centroid_count
        distance_row = pdist2(phenotype_1_centroids(index_1_centroid,:),phenotype_2_centroids);
        distance_row_index = distance_row<radius;
        pair_distance_vector  =  distance_row(distance_row_index);
        pair_distance_vector= pair_distance_vector(:);

        if(~isempty(pair_distance_vector))
            pair_distance_size =[pair_distance_size;sum(distance_row_index(:))];
            pair_distance_mean =[pair_distance_mean; mean(pair_distance_vector)];
            pair_distance_std =[pair_distance_std; std(pair_distance_vector)];
            pair_distance_std_err =[pair_distance_std_err; std(pair_distance_vector)/sqrt(sum(distance_row_index(:)))];
            pair_distance_min =[pair_distance_min; min(pair_distance_vector)];
            pair_distance_max =[pair_distance_max; max(pair_distance_vector)];
            pair_distance_median =[pair_distance_median; median(pair_distance_vector)];
            pair_distance_mode =[pair_distance_mode;mode(pair_distance_vector)];

            non_zero_neighbour_count=non_zero_neighbour_count+1;
        else
            zero_neighbour_count = zero_neighbour_count +1;
        end
    end %Done for this centroid

    phenotype_spatial_pair_distance_metric.pair_distance_size =pair_distance_size;
    phenotype_spatial_pair_distance_metric.pair_distance_mean =pair_distance_mean;
    phenotype_spatial_pair_distance_metric.pair_distance_std =pair_distance_std;
    phenotype_spatial_pair_distance_metric.pair_distance_std_err =pair_distance_std_err;
    phenotype_spatial_pair_distance_metric.pair_distance_min =pair_distance_min;
    phenotype_spatial_pair_distance_metric.pair_distance_max =pair_distance_max;
    phenotype_spatial_pair_distance_metric.pair_distance_median =pair_distance_median;
    phenotype_spatial_pair_distance_metric.pair_distance_mode =pair_distance_mode;

    phenotype_spatial_pair_distance_metric.non_zero_neighbour_count = non_zero_neighbour_count;
    phenotype_spatial_pair_distance_metric.zero_neighbour_count =   zero_neighbour_count;

    tEnd_pair_wise =toc(tStart_pair_wise);
    fprintf('Time taken for one pair %d hours %d minutes and %2.2f seconds for slide\n\n', floor(tEnd_pair_wise/3600),floor(rem(tEnd_pair_wise,3600)/60), rem(tEnd_pair_wise,60));

end
