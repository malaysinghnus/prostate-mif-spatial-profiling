function x= min_error_C(y, j)

    if (j>=length(y))
        j=length(y)-1;
    end

    x=0;
    for  i=1:j+1
        x = x +(i-1)*(i-1)*y(i);
    end
end
    