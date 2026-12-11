%% Neurosynth Threshold Code

thr=10; %top 10% of extrema 
V=ea_load_nii('RMAP_PC_3.nii');
V_img=unique(V.img(~isnan(V.img)));
V_sort=sort(V_img(:));
V_sort_inv=sort(V_img(:),'descend');
%% 
idxi_thr=round(length(V_sort).*thr/100);
thr_min=V_sort(idxi_thr);
thr_max=V_sort_inv(idxi_thr);

idxi_max=find(V.img>=thr_max);
idxi_min=find(V.img<=thr_min);

V_thr_img=NaN(size(V.img));
V_thr_img(idxi_max)=1;
V_thr_img(idxi_min)=1;

V_thr=V;
V_thr.img=V_thr_img;
V_thr.fname='RMAP_PC_3_thr.nii';
ea_write_nii(V_thr);

