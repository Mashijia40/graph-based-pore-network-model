function bwVoxel2=EffPoreExtra(bwVoxel)
% 获得同时和顶端底端相连的孔隙连通分量
bwVoxel=imopen(bwVoxel,strel('disk',3));

bwOrigin=bwVoxel;%原二值三维图像
%获取与底端相连接的孔隙分量
fullPore=true(size(bwVoxel,1),size(bwVoxel,2),round(size(bwVoxel,3)*0.11));
bwHeight1=cat(3,fullPore,bwVoxel);
L1= bwlabeln(bwHeight1);
id1=L1(1,1,1);%与底端相连的分量的标记后id
bw_a=logical(0.*bwHeight1);
bw_a(L1==id1)=1;
bwVoxel=bw_a(:,:,size(fullPore,3)+1:end);
%获取与顶端相连接的孔隙分量
bwHeight2=cat(3,bwVoxel,fullPore);
L2= bwlabeln(bwHeight2);
id2=L2(1,1,end);
bw_b=logical(0.*bwHeight2);
bw_b(L2==id2)=1;
bwVoxel2=bw_b(:,:,1:size(bwVoxel,3));
end