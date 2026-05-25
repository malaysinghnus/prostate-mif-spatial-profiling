%Function to compute clustering metric for given cluster indices
%INPUT:
% idx_dbscan: vector with various cluster id for individual points
%OUTPUT
% num_clusters: Number of uniue clusters
% noise_fraction: Fraction ofdata considered as noise
% mean_cluster_size: Average cluster size
% cluster_size_list: List of individual cluster size
% legend_char: List of <cluster id (cluster_size)>. This will be used in plotting purposes.
%Steps
% 1) identify noise
% 2) count unique clusters
% 3) compute individual cluster size
% 4) compute legend char list

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function   [num_clusters,noise_fraction,mean_cluster_size,cluster_size_list,legend_char] = compute_clustering_metric(idx_dbscan)

    count_noise = sum(idx_dbscan(:) == -1);
    
    if(count_noise>0)
        num_clusters = length(unique(idx_dbscan))-1;
    else
        num_clusters = length(unique(idx_dbscan));
    end

    noise_fraction = count_noise/length(idx_dbscan);
    mean_cluster_size=0;
    
    if(and(count_noise>0,num_clusters>0))
        cluster_size_list = zeros(num_clusters+1,1);
        cluster_size_list(1) = count_noise;
        legend_char{1} = strcat('Noise(',num2str(count_noise,'%d'),')');
        for cluster_id =1:num_clusters
            cluster_size_list(cluster_id+1) =  sum(idx_dbscan(:) == cluster_id);
            legend_char{cluster_id+1} =  strcat(num2str(cluster_id,'%d'),'(',num2str(cluster_size_list(cluster_id+1),'%d'),')');
        end
        mean_cluster_size= mean(cluster_size_list(2:end));
    end
    
    if(and(count_noise>0,num_clusters==0))
        cluster_size_list=count_noise;
        legend_char = strcat('Noise(',num2str(count_noise,'%d'),')');
    end

    if(and(count_noise==0,num_clusters==1))
        cluster_size_list=count_noise;        
        mean_cluster_size=length(idx_dbscan);
        legend_char = strcat('1(',num2str(length(idx_dbscan),'%d'),')');
    end
end
