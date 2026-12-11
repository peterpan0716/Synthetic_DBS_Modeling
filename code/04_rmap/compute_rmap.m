function [RMAP_temp] =compute_rmap(FC_col,I,RMAP_temp)
    for i=1:size(FC_col,1)
        X=FC_col(i,:)';
        RMAP_temp(i,1)=corr(X,I,'Type','Pearson');
    end 
end 