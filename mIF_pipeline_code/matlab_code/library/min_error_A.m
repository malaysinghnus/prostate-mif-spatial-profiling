function x= min_error_A(y, j)

    if (j>=length(y))
        j=length(y)-1;
    end
    y_t = y(1:j+1);
    x =sum(y_t(:));
    
    
end

