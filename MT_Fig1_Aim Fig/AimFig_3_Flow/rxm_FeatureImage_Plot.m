function rxm_FeatureImage_Plot


clc

sp=8;



load 03_Head_Fixed_Frame_Method_Rotations_Traces_raw_5_Microns_Difraction_head_spin_rxmHeadNBT.mat;
% Note that the basis vectors (b1,b2,b3) here have already been normalized!
b1=head_tangent{sp}; % size(b1)=[3,nt]
b2=head_normal{sp}; % B=[b1,b2,b3]. The sequency of 'b1,2,3' is determined by head coordinates below (xup,xdown)
b3=head_binormal{sp};% because 'xup=[head_a1;head_a2;head_a3]', the basis vectors should keep consistent, that is, 'b1' along 'head_a1', 'b2' along 'head_a2',...
clear X Y Z

%% Calculate head orientation in the comoving frame.

% the number of revolution cycles during the recorded time, different for each cell
nspirals=[6.5,8,8.5,8.5,6,7.5,8.5,9.5,9,6,...
    10.5,10.5,11,17,11,14,11,10,9.5,3,...
    4,7.5,10,7,5.5,3,3.5,11,10,10.5];%obtained from trajectory video/pic observation



% Calculate new head orientation: from lab frame to Comoving frame, 1st rotation alignment
load 01_lab_frame_raw_traces_2017_2018.mat;
ns(sp)=size(X{sp},1);
% find rotation/alignment axis
xraw_MP=X{sp}(50,:);yrawMP=Y{sp}(50,:);zraw_MP=Z{sp}(50,:);
CA_MP=rxm_find_centralpath_windowsize(nspirals(sp),xraw_MP,yrawMP,zraw_MP); %central axis of the raw path
%direction of the central axis, used for rotating the raw path
dir_rot_MP=[CA_MP(2,1)-CA_MP(1,1),CA_MP(2,2)-CA_MP(1,2),CA_MP(2,3)-CA_MP(1,3)];
% 1st rotation/alignment of sperm flagellum.
for i_ns = 1:ns(sp)
   [xalign,yalign,zalign]=rxm_align_to_axisX(dir_rot_MP,X{sp}(i_ns,:),Y{sp}(i_ns,:),Z{sp}(i_ns,:));
   XAlign{sp}(i_ns,:)=xalign;YAlign{sp}(i_ns,:)=yalign;ZAlign{sp}(i_ns,:)=zalign;
end
% Translate the aligned flagellum and make the X coordinates of the first tail points at all instants 0.
XCo_1{sp}=XAlign{sp}-repmat(XAlign{sp}(1,:),ns(sp),1);
YCo_1{sp}=YAlign{sp};
ZCo_1{sp}=ZAlign{sp}; 
% 1st rotation/alignment of sperm head
[b1_1stX,b1_1stY,b1_1stZ]=rxm_align_to_axisX(dir_rot_MP,b1(1,:),b1(2,:),b1(3,:));%tangent vector: head_a1
[b2_1stX,b2_1stY,b2_1stZ]=rxm_align_to_axisX(dir_rot_MP,b2(1,:),b2(2,:),b2(3,:));%normal vector: head_a2
[b3_1stX,b3_1stY,b3_1stZ]=rxm_align_to_axisX(dir_rot_MP,b3(1,:),b3(2,:),b3(3,:));%binormal vector: head_a3
clear X Y Z 


% Calculate new head orientation: from lab frame to Comoving frame, 2nd rotation alignment
% find rotation/alignment axis
AX = mean(XCo_1{sp},2); % X coordinates of average flagellum: ns*1 array
AY = mean(YCo_1{sp},2);
AZ = mean(ZCo_1{sp},2);
dir_rot_m1=[AX(end)-AX(1),AY(end)-AY(1),AZ(end)-AZ(1)];
[AX1,AY1,AZ1]=rxm_align_to_axis_Y(dir_rot_m1,AX,AY,AZ); % align with negative Y
dir_rot_m2=[AX1(end)-AX1(1),AY1(end)-AY1(1),AZ1(end)-AZ1(1)];
% 2nd rotation/alignment of sperm head
[b1_2ndX,b1_2ndY,b1_2ndZ]=rxm_align_to_axis_Y(dir_rot_m1,b1_1stX,b1_1stY,b1_1stZ);%tangent vector: head_a1
[b2_2ndX,b2_2ndY,b2_2ndZ]=rxm_align_to_axis_Y(dir_rot_m1,b2_1stX,b2_1stY,b2_1stZ);%normal vector: head_a2
[b3_2ndX,b3_2ndY,b3_2ndZ]=rxm_align_to_axis_Y(dir_rot_m1,b3_1stX,b3_1stY,b3_1stZ);%binormal vector: head_a3

[b1_2ndX,b1_2ndY,b1_2ndZ]=rxm_align_to_axisX(dir_rot_m2,b1_2ndX,b1_2ndY,b1_2ndZ);%tangent vector: head_a1
[b2_2ndX,b2_2ndY,b2_2ndZ]=rxm_align_to_axisX(dir_rot_m2,b2_2ndX,b2_2ndY,b2_2ndZ);%normal vector: head_a2
[b3_2ndX,b3_2ndY,b3_2ndZ]=rxm_align_to_axisX(dir_rot_m2,b3_2ndX,b3_2ndY,b3_2ndZ);%binormal vector: head_a3


% new basis vectors for sperm in comoving frame:
b1_co =[b1_2ndX;b1_2ndY;b1_2ndZ];
b2_co =[b2_2ndX;b2_2ndY;b2_2ndZ];
b3_co =[b3_2ndX;b3_2ndY;b3_2ndZ];
% Now the tangent vector b1_co points from the conjunction of sperm head and tail to the head center, in the comoving frame.
    
    
clear X Y Z    

%% read flagellum data in the comoving frame.

load Comoving_Frame_2ndAlign_raw_rxmSSppxyz.mat;
nt=size(X{sp},2);
ns=size(X{sp},1);


% (time in seconds)  
dt = 1/90; % Each frame is taken every (1/293) seconds => 1.00 s corresponds to 293 video data frames (framerate was 293fps).
tRange = 0:dt:(nt-1)*dt;
load FreeSperm_Frequency.mat;
ncycles = tRange(end)*CF_Freq(sp);%number of revolution cycles in the lab frame, during the recording time


%ns=size(X{sp},1);nt=size(X{sp},2);
a=arclength(X{sp},Y{sp},Z{sp});
a=mean(a(end,:));


%% generate sperm head: humanoid size

 %creating mesh for sperm head provide by Hermes
    Ndiv = 60;
    radius_plot = 1.2/56;%normalized
    head_type = 1;    
    [Xhead,Yhead,Zhead] = sperm_head3D_shape(radius_plot, head_type, Ndiv);%size(Zhead)=[61 61]
    scal=1.3;  %scal=1.3;   
    Xhead=Xhead*scal;Yhead=Yhead*scal;Zhead=Zhead*scal;
    % translate the head to make the 'neck' point at origin [0 0 0].
    xneck=max(max(Xhead));Xhead=Xhead-xneck;
    
    M1=size(Xhead,1);M2=size(Xhead,2);M=M1*M2;
    % head upside
    [zup_row,zup_col]=find(Zhead>=0); %length(zup_row)=1891
    Zhead_up=nan(size(Zhead));Xhead_up=nan(size(Xhead));Yhead_up=nan(size(Yhead));
    for i = 1:length(zup_row)
        Zhead_up(zup_row(i),zup_col(i))=Zhead(zup_row(i),zup_col(i));
        Xhead_up(zup_row(i),zup_col(i))=Xhead(zup_row(i),zup_col(i));
        Yhead_up(zup_row(i),zup_col(i))=Yhead(zup_row(i),zup_col(i));
    end
    xup=[reshape(Xhead_up,M,1);reshape(Yhead_up,M,1);reshape(Zhead_up,M,1)]; 
    % head downside
    [zdown_row,zdown_col]=find(Zhead<=0);%length(zdown_row)=1891
    Zhead_down=nan(size(Zhead));Xhead_down=nan(size(Xhead));Yhead_down=nan(size(Yhead));
    for i = 1:length(zdown_row)
        Zhead_down(zdown_row(i),zdown_col(i))=Zhead(zdown_row(i),zdown_col(i));
        Xhead_down(zdown_row(i),zdown_col(i))=Xhead(zdown_row(i),zdown_col(i));
        Yhead_down(zdown_row(i),zdown_col(i))=Yhead(zdown_row(i),zdown_col(i));
    end   
    xdown=[reshape(Xhead_down,M,1);reshape(Yhead_down,M,1);reshape(Zhead_down,M,1)]; 


%% plot: set-up.

% Font options for printing figures
fs=70;
fn='times';

fig=2;
figure(fig)  
set(gcf,'color','w','units','normalized','outerposition',[0 0 1 1]) % make it white background
clf;hold on;
axis equal; 
box off; axis off;  %box on; axis on; %
view([-55 5]);

%% Plot sperm.
if 0  % 绘制多个sperm snapshots（透明度渐变）。
    nclrs = round(nt/ncycles)
    [CF_Freq(sp) ncycles nclrs]
    clrs = colormap(parula(nclrs)); 
    idx_i = 1;
    
    % Transparency parameter.
    FAlpha_mat_temp = linspace(-1,0,100);
    FAlpha_mat = 10.^FAlpha_mat_temp;
    ind_alpha = [5 30 60 75 85 95 100]; 
            
    i_alpha_temp = 1;   

    
    for i_nt=[5, nclrs+8, 11, nclrs+10,  14, 2]    
            
    % 不同时刻的精子位置需要稍微移动一些距离，for better visualization.
    Tx_mat = [0.02 0 0 -0.03  -0.04 0];
    Ty_mat = [0.0500    0.0200   0.0200  -0.040  0.0400    0.0600];
    Tz_mat = [0.025 0 0 0.02  0.02 0.05];
    Tx = Tx_mat(idx_i); Ty = Ty_mat(idx_i); Tz = Tz_mat(idx_i);
    idx_i = idx_i+1;
    
    % 挪动精子位置：tail
    Xt = X{sp}(:,i_nt)./a+Tx;
    Yt = Y{sp}(:,i_nt)./a+Ty;
    Zt = Z{sp}(:,i_nt)./a+Tz;
    
    % head位置
    B=[b1_co(:,i_nt),b2_co(:,i_nt),b3_co(:,i_nt)]; %orientation matrix (normalized) for sperm head
    neck=[Xt(2),Yt(2),Zt(2)];
    % head surface rotation and translation
             % upside head
             xupR=ApplyRotationMatrix(B,xup);
             xupT=TranslatePoints(xupR,neck);
             [head_up_x,head_up_y,head_up_z]=ExtractComponents(xupT);
             head_up_x=reshape(head_up_x,M1,M2);head_up_y=reshape(head_up_y,M1,M2);head_up_z=reshape(head_up_z,M1,M2);            
             % downside head
             xdownR=ApplyRotationMatrix(B,xdown);
             xdownT=TranslatePoints(xdownR,neck);
             [head_down_x,head_down_y,head_down_z]=ExtractComponents(xdownT);
             head_down_x=reshape(head_down_x,M1,M2);head_down_y=reshape(head_down_y,M1,M2);head_down_z=reshape(head_down_z,M1,M2);

    % Plot sperm head.
             i_alpha_temp = i_alpha_temp+1;
             i_alpha = ind_alpha(i_alpha_temp);
             FAlpha = FAlpha_mat(i_alpha);
             s1= surf(head_up_x,head_up_y,head_up_z);
             s2= surf(head_down_x,head_down_y,head_down_z);
             cc = nan(size(s1.CData,1),size(s1.CData,2),3); cc(:,:,1)=218/255; cc(:,:,2)=207/255; cc(:,:,3)=168/255;s1.CData=cc; 
             cc = nan(size(s1.CData,1),size(s1.CData,2),3); cc(:,:,1)=177/255; cc(:,:,2)=24/255; cc(:,:,3)=45/255;s2.CData=cc; 
             s1.FaceAlpha = FAlpha;
             s2.FaceAlpha = FAlpha;  
    %plot sperm tail 
             PlotTailCylinder_AimFig(Xt,Yt,Zt,FAlpha,fig)     

                  
    end 
    
    
elseif 1 % 绘制单个sperm snapshot。
    for i_nt= 2    
            
    % 不同时刻的精子位置需要稍微移动一些距离，for better visualization.
    %Tx = 0; Ty = 0.06; Tz = 0.05;
    Tx = 0; Ty = 0; Tz = 0;
    
    % 挪动精子位置：tail
    Xt = X{sp}(:,i_nt)./a +Tx;
    Yt = Y{sp}(:,i_nt)./a +Ty;
    Zt = Z{sp}(:,i_nt)./a +Tz;
    
    % head位置
    B=[1 0 0; 0 -1 0; 0 0 -1];   %[b1_co(:,i_nt),b2_co(:,i_nt),b3_co(:,i_nt)]; %orientation matrix (normalized) for sperm head
    neck=[Xt(2),Yt(2),Zt(2)];
    % head surface rotation and translation
             % upside head
             xupR=ApplyRotationMatrix(B,xup);
             xupT=TranslatePoints(xupR,neck);
             [head_up_x,head_up_y,head_up_z]=ExtractComponents(xupT);
             head_up_x=reshape(head_up_x,M1,M2);head_up_y=reshape(head_up_y,M1,M2);head_up_z=reshape(head_up_z,M1,M2);            
             % downside head
             xdownR=ApplyRotationMatrix(B,xdown);
             xdownT=TranslatePoints(xdownR,neck);
             [head_down_x,head_down_y,head_down_z]=ExtractComponents(xdownT);
             head_down_x=reshape(head_down_x,M1,M2);head_down_y=reshape(head_down_y,M1,M2);head_down_z=reshape(head_down_z,M1,M2);

    % Plot sperm head.
             FAlpha = 1;
             s1= surf(head_up_x,head_up_y,head_up_z);
             s2= surf(head_down_x,head_down_y,head_down_z);
             cc = nan(size(s1.CData,1),size(s1.CData,2),3); cc(:,:,1)=218/255; cc(:,:,2)=207/255; cc(:,:,3)=168/255;s1.CData=cc; 
             cc = nan(size(s1.CData,1),size(s1.CData,2),3); cc(:,:,1)=177/255; cc(:,:,2)=24/255; cc(:,:,3)=45/255;s2.CData=cc; 
             s1.FaceAlpha = FAlpha;
             s2.FaceAlpha = FAlpha;  
    %plot sperm tail 
             PlotTailCylinder_AimFig(Xt,Yt,Zt,FAlpha,fig)     

                  
    end 
    
end

shading interp              


%% Plot flow: counter vortex.
if 1
    % Get flow field.
    load CloseFlow_CF_alpha1_YL0.4.mat;
    
    xg=linspace(xl_field(1),xl_field(2),Nx_field);
    yg=linspace(yl_field(1),yl_field(2),Ny_field); 
    zg=linspace(zl_field(1),zl_field(2),Nz_field); 
    [Xg,Yg,Zg]=meshgrid(xg,yg,zg);   
    
    Ug_mean = mean(Ug,2);
    Vg_mean = mean(Vg,2);
    Wg_mean = mean(Wg,2);
    Ug_mean = reshape(Ug_mean,size(Xg,1),size(Xg,2),size(Xg,3));
    Vg_mean = reshape(Vg_mean,size(Xg,1),size(Xg,2),size(Xg,3));
    Wg_mean = reshape(Wg_mean,size(Xg,1),size(Xg,2),size(Xg,3));
    
    vel_raw=(Ug_mean.*Ug_mean+Vg_mean.*Vg_mean+Wg_mean.*Wg_mean).^0.5; 
    vel_nd=vel_raw.*2*pi;  %in units of 'flagellum length/ beat cycle',
    
    % Plot flow streamlines and cones.
    if 0 %for YL=[-0.2 0.2].        
        [sx_3D,sy_3D,sz_3D] = meshgrid(xg([17 18]),yg([1 21]),zg([11])); 
        Generate_FlowStreamlines(Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_3D,sy_3D,sz_3D, vel_nd);
        [sx_3D,sy_3D,sz_3D] = meshgrid(xg([17 18]),yg([11]),zg([1 21])); 
        Generate_FlowStreamlines(Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_3D,sy_3D,sz_3D, vel_nd);
    elseif 0 %for YL=[-0.4 0.4]，流线偏外圈，离精子有点距离.
        [sx_3D,sy_3D,sz_3D] = meshgrid(xg([24:25 50:52]),yg([13 31]),zg([21]));  
        %[sx_3D,sy_3D,sz_3D] = meshgrid(xg([25 50]),yg([12 30]),zg([21]));  
        Generate_FlowStreamlines(Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_3D,sy_3D,sz_3D, vel_nd);
        [sx_3D,sy_3D,sz_3D] = meshgrid(xg([24:25 50:52]),yg([21]),zg([13 31])); 
        %[sx_3D,sy_3D,sz_3D] = meshgrid(xg([25 50]),yg([21]),zg([12 30])); 
        Generate_FlowStreamlines(Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_3D,sy_3D,sz_3D, vel_nd);
    else %for YL=[-0.4 0.4]，流线偏内圈，离精子较近.
        % 尾巴附近涡旋。
        [sx_3D,sy_3D,sz_3D] = meshgrid(xg([47:48]),yg([14 28]),zg([21]));  
        Generate_FlowStreamlines(Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_3D,sy_3D,sz_3D, vel_nd);    
        [sx_3D,sy_3D,sz_3D] = meshgrid(xg([47:48]),yg([21]),zg([14 28]));  
        Generate_FlowStreamlines(Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_3D,sy_3D,sz_3D, vel_nd);    
        % 头部附近漩涡。
        [sx_3D,sy_3D,sz_3D] = meshgrid(xg([27:28]),yg([15 27]),zg([16]));  
        Generate_FlowStreamlines(Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_3D,sy_3D,sz_3D, vel_nd); 
        [sx_3D,sy_3D,sz_3D] = meshgrid(xg([27:28]),yg([21]),zg([14 28]));  
        Generate_FlowStreamlines(Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_3D,sy_3D,sz_3D, vel_nd); 
    end
    
    
    shading interp
    colormap(gca,'parula')
    %colorbar; 
    caxis([0 0.008]);  %caxis([0 0.003]);   
 
    % Plot cone arrows.
    if 0    %for YL=[-0.4 0.4]，流线偏外圈，离精子有点距离. <== 适用于多个sperm snapshots。
        % 头部： 左右2个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(8),yg([2 24 38]),zg([3 20 40]));  scal1 = 1000;  
        Plot_StreamCone_2_horizontal(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 头部： 下面的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(8),yg([2 20 38]),zg([1 3 40]));  scal1 = 1000;
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 头部： 上面的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(8),yg([2 26 38]),zg([1 40 1]));  scal1 = 1000;
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 尾巴： 上面的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(74),yg([1 28 40]),zg([3 37 41]));  scal1 = 700;  
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 尾巴： 下面的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(74),yg([1 22 40]),zg([1 1 37]));  scal1 = 900;  
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 尾巴： 左边的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(74),yg([1 5 24]),zg([3 23 40]));  scal1 = 700;  
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 尾巴： 右边的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(74),yg([4 33 36]),zg([3 13 40]));  scal1 = 500;  
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        %Plot_StreamCone(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone2,sy_cone2,sz_cone2,scal2)
    else    %for YL=[-0.4 0.4]，流线偏内圈，离精子较近. <== 适用于单个sperm snapshot。
        % 头部： 左右2个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(12),yg([5 24 34]),zg([3 20 40]));  scal1 = 500;  
        Plot_StreamCone_2_horizontal(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 头部： 下面的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(12),yg([2 18 38]),zg([1 5 40]));  scal1 = 500;
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 头部： 上面的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(12),yg([2 20 38]),zg([1 37 1]));  scal1 = 500;
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 尾巴： 上面的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(74),yg([1 18 40]),zg([3 35 41]));  scal1 = 500;  
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 尾巴： 下面的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(74),yg([1 24 40]),zg([1 5 37]));  scal1 = 700;  
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 尾巴： 左边的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(74),yg([1 5 24]),zg([3 19 40]));  scal1 = 550;  
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)
        % 尾巴： 右边的1个箭头。
        [sx_cone1,sy_cone1,sz_cone1] = meshgrid(xg(55),yg([4 27 36]),zg([3 30 40]));  scal1 = 200;  
        Plot_StreamCone_1(fig,Xg,Yg,Zg,Ug_mean,Vg_mean,Wg_mean,sx_cone1,sy_cone1,sz_cone1,scal1)       
    end
    
end


%% Plot slice planes.
% Plot 2D slice planes (YZ cross-sections).
if 0
    XL1_mat = [0 0.5];  
    for i_x = 1:length(XL1_mat)
        XL_temp=[XL1_mat(i_x) 1];
        YL_temp=[-0.4 0.4];
        ZL_temp=[-0.4 0.4]; 
        [xgrid,ygrid,zgrid] = meshgrid(linspace(XL_temp(1),XL_temp(2),10),...
                    linspace(YL_temp(1),YL_temp(2),10),...
                    linspace(ZL_temp(1),ZL_temp(2),10));  
        if 0% translucent plane color: blue.
            CO(:,:,1) = ones(10)*.0; % red 
            CO(:,:,2) = ones(10)*.4470; % green 
            CO(:,:,3) = ones(10)*0.7410; % blue 
            surfX = surf(reshape(xgrid(:,1,:),[10 10]),reshape(ygrid(:,1,:),[10 10]),reshape(zgrid(:,1,:),[10,10]), CO, 'FaceAlpha',0.1);         
        else% translucent plane color: honeydew.
           CO(:,:,1) = ones(10)*240/255; % red 
           CO(:,:,2) = ones(10)*255/255; % green 
           CO(:,:,3) = ones(10)*240/255; % blue 
           surfX = surf(reshape(xgrid(:,1,:),[10 10]),reshape(ygrid(:,1,:),[10 10]),reshape(zgrid(:,1,:),[10,10]), CO, 'FaceAlpha',i_x*0.2);  
        end
        surfX.EdgeColor='none';
    end
end



%% 打光。

l1=light;
l1.Color = [1 1 1];
l1.Style = 'local';  %'infinite';  %
l1.Position = [0.8 0 -0.1];  %l1.Position = [0.6 0.1 0.1];
%l2=light;
%l2.Color = [1 1 1];
%l2.Style = 'local';  %'infinite';  %
%l2.Position = [0.3 0.1 0.5];
l4=light;
l4.Color = [1 1 1];
l4.Style = 'local';  %'infinite';  %
l4.Position = [-0.5 -0.4 -0.1];
l5=light;
l5.Color = [1 1 1];
l5.Style = 'local';  %'infinite';  %
l5.Position = [-0.5 0.2 0.5];

lighting gouraud   %phong  %flat  %
material metal  %shiny     
  
xlim([-0.32 1]); ylim([-0.35 0.3]); zlim([-0.35 0.35]); 