%Function to convert column names in CSV to full elaborate names for plots
%INPUT:
% yaxisname: CSV header name
%OUTPUT
% yaxisname: Full elaborate feature name to be used for plots
%Steps
% 1) replace the text in CSV header with appropriate names
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function yaxisname = check_pair_name(yaxisname)

    yaxisname = strrep(yaxisname,' mean of min', ' Mean of Nearest Neighbour Distance (Micron)');
    yaxisname = strrep(yaxisname,' median of min', ' Median of Nearest Neighbour Distance (Micron)');
    yaxisname = strrep(yaxisname,' mode of min', ' Mode of Nearest Neighbour Distance (Micron)');

    yaxisname = strrep(yaxisname,' mean of median', ' Mean of Median Neighbour Distance (Micron)');
    yaxisname = strrep(yaxisname,' median of median',' Median of Median Neighbour Distance (Micron)');
    yaxisname = strrep(yaxisname,' mode of median',' Mode of Median Neighbour Distance (Micron)');

    yaxisname = strrep(yaxisname,' mean of mean', ' Mean of Mean Neighbour Distance (Micron)');
    yaxisname = strrep(yaxisname,' median of mean',' Median of Mean Neighbour Distance (Micron)');
    yaxisname = strrep(yaxisname,' mode of mean',' Mode of Mean Neighbour Distance (Micron)');

    yaxisname = strrep(yaxisname,' mean of mode',' Mean of Mode Neighbour Distance (Micron)');
    yaxisname = strrep(yaxisname,' median of mode',' Median of Mode Neighbour Distance (Micron)');
    yaxisname = strrep(yaxisname,' mode of mode',' Mode of Mode Neighbour Distance (Micron)');

    yaxisname = strrep(yaxisname,' mean of neighbour count',' Mean of Neighbour Count');
    yaxisname = strrep(yaxisname,' median of neighbour count',' Median of Neighbour Count');
    yaxisname = strrep(yaxisname,' mode of neighbour count',' Mode of Neighbour Count');

    yaxisname = strrep(yaxisname,' mean of neighbour density mm',' Mean of Neighbour Density (#cells/mm^2)');
    yaxisname = strrep(yaxisname,' median of neighbour density mm',' Median of Neighbour Density (#cells/mm^2)');
    yaxisname = strrep(yaxisname,' mode of neighbour density mm',' Mode of Neighbour Density (#cells/mm^2)');
    
end
