%Function to convert tic to time string
%%INPUT
%toc_tEnd: tics by toc()

%OUTPUT:
% DateString: time string in hh:mm:ss format

% % All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function DateString = convert_tic_to_time(toc_tEnd)

    hh = floor(toc_tEnd/3600);
    mm=floor(rem(toc_tEnd,3600)/60);
    ss= floor(rem(toc_tEnd,60));

    if(hh<10)
        hh = num2str(hh,'0%d');
    else
        hh = num2str(hh,'%d');
    end

    if(mm<10)
        mm = num2str(mm,'0%d');
    else
        mm = num2str(mm,'%d');
    end

    if(ss<10)
        ss = num2str(ss,'0%d');
    else
        ss = num2str(ss,'%d');
    end
    
    DateString = sprintf('%s:%s:%s',hh,mm,ss);
end