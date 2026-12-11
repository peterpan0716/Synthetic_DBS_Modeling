%%
V=ea_load_nii('Yeo2011_7Networks_MNI152 (Yeo 2011).nii');
ntwrk={'visual','somatomotor','dorsal_attention','ventral_attention','limbic','frontoparietal','DMN'};
for i=1:7
    idxi=find(V.img==i);
    V_temp=zeros(size(V.img));
    V_temp(idxi)=1;
    %%
    V_rev=V;
    V_rev.img=V_temp;
    V_rev.fname=char("Yeo_"+ntwrk{i}+".nii");
    ea_write_nii(V_rev);
end 
%%
PC_map=ea_load_nii('RMAP_PC_1.nii');
cn_ntwrk=ea_load_nii('Yeo_DMN.nii');

%%
temp=ea_load_nii('RMAP_PC_1.nii'); %because vox size of 0.5mm 
nii_2=temp;
mat_2=nii_2.mat;

for jj=1:7
nii=ea_load_nii(char("Yeo_"+ntwrk{jj}+".nii")); %HIFU Lesion Volume Input
max_val=max(nii.img(:));
min_val=min(nii.img(:));
[X,Y,Z]=ind2sub(size(nii.img),find(nii.img(:)>min_val));
XYZvox=[X,Y,Z,ones(size(X,1),1)];
XYZmm=nii.mat*XYZvox';
%% convertion
pcavox = NaN(nii_2.dim);
transf=inv(mat_2);
for i = 1:size(XYZmm,2)
    coors=transf*XYZmm(:,i);
    coors=floor(coors(1:3));
    pcavox(coors(1),coors(2),coors(3))=1; %outcome_scores(kk); %nii.img(X(i),Y(i),Z(i)); %1;  
end 
pcavox_cell=pcavox(:);
%
PPV_rev=nii_2;
PPV_rev.img=reshape(pcavox_cell,nii_2.dim);
PPV_fname_tit=char("Yeo_"+ntwrk{jj}+"_Rev.nii");
PPV_rev.fname=char(PPV_fname_tit);
ea_write_nii(PPV_rev);
end 
%% Spatial Correlation
for i=1:3
PC_map=ea_load_nii(char("RMAP_PC_"+string(i)+".nii"));
    for j=1:7
        Yeo_map=ea_load_nii(char("Yeo_"+ntwrk{j}+"_Rev.nii"));
        PC_img=PC_map.img(:);
        Yeo_img=Yeo_map.img(:);
        [rho,pval] = corr(PC_img',Yeo_img','Type','Spearman','Rows','complete');
    end
end 
%% T-Test 
t_col=[];
p_col=[];
for i=1:3
PC_map=ea_load_nii(char("RMAP_PC_"+string(i)+".nii"));
    for j=1:7
        Yeo_map=ea_load_nii(char("Yeo_"+ntwrk{j}+"_Rev.nii"));
        PC_img=PC_map.img(:);
        Yeo_img=Yeo_map.img(:);
        
        idxi_1=find(round(Yeo_img)==1);
        idxi_2=find(round(Yeo_img)~=1);

        PC_idxi_1=PC_img(idxi_1);
        PC_idxi_1(isnan(PC_idxi_1))=[];

        PC_idxi_2=PC_img(idxi_2);
        PC_idxi_2(isnan(PC_idxi_2))=[];
        
        [~,p,~,stats] = ttest2(PC_idxi_1,PC_idxi_2);
        t_col(i,j)=stats.tstat;
        p_col(i,j)=p;
    end
end 

%% 
 t_vec=t_col(3,:);
 [B,I] = sort(t_vec,'descend');
 ntwrk_sort=ntwrk(I)
