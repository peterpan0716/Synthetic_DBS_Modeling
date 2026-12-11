mean_XYZvox_col=[];
mean_XYZmm_col=[];

for jj=1:length(aa_SW)
        in_tit=aa_SW(jj).name;
        nii=ea_load_nii(char(in_tit)); %STN Volume Input
        max_val=max(nii.img(:));
        min_val=min(nii.img(:));
        [X,Y,Z]=ind2sub(size(nii.img),find(nii.img(:)>min_val));
        XYZvox=[X,Y,Z,ones(size(X,1),1)];
        XYZmm=nii.mat*XYZvox';
        XYZmm=XYZmm';
        XYZmm=XYZmm(:,1:3);
        XYZvox=[X,Y,Z];
        mean_XYZvox=[mean(XYZvox(:,1)),mean(XYZvox(:,2)),mean(XYZvox(:,3))];
        mean_XYZvox_col=[mean_XYZvox_col;mean_XYZvox];

        mean_XYZmm=[mean(XYZmm(:,1)),mean(XYZmm(:,2)),mean(XYZmm(:,3))];
        mean_XYZmm_col=[mean_XYZmm_col;mean_XYZmm];
end 

scatter3(mean_XYZmm_col(:,1), mean_XYZmm_col(:,2), mean_XYZmm_col(:,3),100,'filled','MarkerFaceColor','red')

save("mean_XYZmm_col.mat","mean_XYZmm_col");
save("mean_XYZvox_col.mat","mean_XYZvox_col");