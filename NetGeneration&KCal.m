%本代码用于生成流量/阻力测算所需的图论网络,使用模块化编程
%2023年8月18日
% 本代码适用于根据"F:\科研\2025年7月 基于图论与形态学变换的孔隙网络表征与渗透率推算研究\图像\测算关键信息"中既有结果进行运算
% 
clear;
clc;
%%
%需要将待被表征的三维二值联通分量命名为bwfilted
minLength=8;
viscosity=0.001;%流体的粘度
%bwfilted=bwfilted(1:1000,1:1000,:);%部分文件太大，超内存
percent_origin=sum(bwfilted,'all')*100/numel(bwfilted);%初始孔隙网络1元素的百分比（应<50)
%% 获得同时和顶端底端相连的孔隙连通分量

bwOrigin=bwfilted;%原二值三维图像
bwVoxel=EffPoreExtra(bwfilted);
clear bwUrl percent_origin;
%% 获取完整有效骨架 
bwVoxel2=cat(3,flip(bwVoxel, 3),bwVoxel,flip(bwVoxel, 3));
bwVoxel2=bwVoxel2(:,:,size(bwVoxel,3)-49:2*size(bwVoxel,3)+50);
BWSKEL=bwskel(bwVoxel2,'MinBranchLength',minLength);
BWSKEL=BWSKEL(:,:,51:50+size(bwVoxel,3));
clear bwVoxel2 percent_origin minLength;
%% 获取节点与边，并进行整理，量测各边的重要参数
[~,node,Link]=Skel2Graph3D(BWSKEL,0);

% 整理删减各link
Link=struct2table(Link);
MainEdgeId=mode(Link.label(:));
LinkDelRow= Link.label~=MainEdgeId;
Link(LinkDelRow,:)=[];%整理后的node列表
node= struct2table(node);
% Idx指该node在bwVoxel中对应体素线性索引

% 整理删减各node
node = addvars(node, (1:size(node,1))', 'Before', 1, 'NewVariableNames', 'Number');
nodeDelrow=cellfun('isempty',node.links) & node.comz>5 & node.comz<=(size(bwOrigin,3)-4) | node.ep==1 & cellfun('isempty', node.links) | node.label~=MainEdgeId;%待删除的node行逻辑数组
NodeNames_all=strings(size(node,1),1);%全部节点的名称（字符串数组，开头无空格）
for i=1:size(node,1) %
NiIdx=node.idx{i,1};
NodeNames_all(i)=num2str(NiIdx(1));%用idx给各个node命名
end
node(nodeDelrow,:)=[];%整理后的node列表
clear LinkDelRow NiIdx MainEdgeId;

%！！！此环节很费时！！！
tStart = tic;
[Resistense,Volume] =LinkParaCal2(bwVoxel,BWSKEL,Link,viscosity);% 量测各边Link的重要参数
tUsed_ParaCal= toc(tStart)/60;%量测Link参数耗时,单位：min
%% 根据前述节整理后的link和node生成网络
nodeIn=node.comz<=0.2*size(bwVoxel,3) & node.ep==1 & ~cellfun('isempty', node.links);%输入节点的体素索引
nodeOut=node.comz>=(0.8*size(bwVoxel,3)) & node.ep==1 & ~cellfun('isempty', node.links);%输出节点的体素索引
NodeNames_In=NodeNames_all(nodeIn,:);% in节点的名称（开头无空格）
NodeNames_Out=NodeNames_all(nodeOut,:);%out节点的名称（开头无空格）
NodeNames_delted=NodeNames_all(nodeDelrow,:);%需被删除节点的名称（开头无空格）
G = graph(Link.n1,Link.n2,Volume,NodeNames_all);%暂时依据全部node和link建立图网络
G_cost= graph(Link.n1,Link.n2,Resistense,NodeNames_all);%各边渗流阻力图网络（后面要将Curvature替换为描述各通道阻力的数组）
G=rmnode(G,NodeNames_delted);
G_cost=rmnode(G_cost,NodeNames_delted);%G_cost的整理操作追随G
plot(G);% 至此构建的图中，边无多余，节点有需要去除的
clear nodeIn nodeOut NodeNames_all nodeDelrow NodeNames_delted;
G=addnode(G,{'in' 'out'});%增添输入端in和输出端out
G=addedge(G, NodeNames_In,repmat({'in'},numel(NodeNames_In), 1),max(Volume,[],"all")*0.6);%增添进口各node与in的边，容量为无穷大
G=addedge(G, NodeNames_Out,repmat({'out'},numel(NodeNames_Out), 1),max(Volume,[],"all")*0.6);%增添出口各node与out的边，容量为无穷大
plot(G); %至此形成包含有效节点和进出口的端点的图网络
G_cost=addnode(G_cost,{'in' 'out'});%增添输入端in和输出端out
G_cost=addedge(G_cost, NodeNames_In,repmat({'in'},numel(NodeNames_In), 1),ones(numel(NodeNames_In), 1)*0.01);%增添进口各node与in的边，渗流阻力为0
G_cost=addedge(G_cost, NodeNames_Out,repmat({'out'},numel(NodeNames_Out), 1),ones(numel(NodeNames_Out),1)*0.01);%增添出口各node与out的边，渗流阻力为0
%% 基于最小阻力的最大流计算
[mf,GF]=maxflow(G,'in','out');%首次获取in和out间最大流mf，及相应的流量分布GF
G=simplify(G,'sum');
GF=simplify(GF,'sum');
G_cost=simplify(G_cost,'sum');
G_cost_Matrix=full(adjacency(G_cost,'weighted'));%表示渗流阻力分布连接矩阵

for i=1:200 % 多次迭代 原理：B站：睿智小课堂-图与网络(四)(最小费用最大流问题)
    %首先依据流量分布确定其增流网络
    capacityMatrix=full(adjacency(G,'weighted'));%表示容量分布连接矩阵
    flowMatrix=full(adjacency(GF,'weighted'));% 流量矩阵
    aug_cost_Matrix=zeros(size(G_cost_Matrix));%增流网络的费用连接矩阵（关于斜对角对称）
    aug_Df_Matrix=zeros(size(capacityMatrix));%增流网络的连接矩阵
    k=0;
    %% 计算增流网络及其费用网络各边
    for a=1:size(capacityMatrix,1)-1
        for b=a+1:size(capacityMatrix,1)
            if capacityMatrix(a,b)~=0 %若当前边存在容量
                Cap=capacityMatrix(a,b);
                Flow=flowMatrix(a,b);
                Flow2=flowMatrix(b,a);
                if Flow==0 && Flow2==0%如果有容量但均无流量
                    aug_Df_Matrix(a,b)=Cap;%增流网络将它加上了
                    aug_cost_Matrix(a,b)=G_cost_Matrix(a,b);%耗费等于原耗费
                elseif (Flow==Cap && Flow2==0)|| (Flow==0 && Flow2==Cap) %如果单向满容量
                    if Flow==Cap %如果正向Flow满流量
                        aug_Df_Matrix(b,a)=Flow;%新增负向满弧
                        aug_cost_Matrix(b,a)=-1*G_cost_Matrix(a,b);%则新增反向弧费用负值
                        k=k+1;
                    else %如果负向Flow2满流量
                        aug_Df_Matrix(a,b)=Flow2;%新增负向满弧
                        aug_cost_Matrix(a,b)=-1*G_cost_Matrix(a,b);%则新增反向弧费用负值
                    end
                elseif (Flow>0 && Flow<Cap && Flow2==0) || (Flow2>0 && Flow2<Cap && Flow==0)%若单向有流量，对向为0
                    if Flow>Flow2 %如果正向未满流量，负向无流量
                        aug_Df_Matrix(a,b)=abs(Cap-Flow);%正向弧为流量和容量间差额
                        aug_Df_Matrix(b,a)=Flow;
                        aug_cost_Matrix(a,b)=G_cost_Matrix(a,b);
                        aug_cost_Matrix(b,a)=-1*G_cost_Matrix(a,b);
                        k=k+1;
                    elseif Flow<Flow2  %如果正向无流量，负向未满流量
                        aug_Df_Matrix(a,b)=Flow2;
                        aug_Df_Matrix(b,a)=abs(Cap-Flow2);
                        aug_cost_Matrix(a,b)=-1*G_cost_Matrix(a,b);
                        aug_cost_Matrix(b,a)=G_cost_Matrix(a,b);
                        k=k+1;
                        % 至此，aug_cost_Matrix体现各弧的渗流费用
                    end
                end
            end
        end
    end
    clear Flow Flow2 capacityMatrix flowMatrix；
    %% 构建增流网络及其费用网络，并分析寻求其中费用图中负回路
    aug_Df=digraph(aug_Df_Matrix,G.Nodes.Name);%构建增流网络
    aug_cost_Df=digraph(aug_cost_Matrix,G.Nodes.Name);%构建增流费用网络
    clear singleEdgeNodes Flow Flow2 a b minLength；
    [~,edgecycles]=allcycles(aug_cost_Df,'MaxNumCycles',300,'MaxCycleLength',20);%获取增流费用网络中全部回路
    edgecycles_cost=zeros(size(edgecycles));%用于存放基于各边确定该回路上流量
    [aug_sOut,aug_tOut]=findedge(aug_Df);%增流网络各边的目标节点 ID sOut 和 tOut
    % 遍历每个回路，获取其渗流费用之和，寻求其中的负回路
    for n=1:size(edgecycles,1) %遍历到第n个回路
        edgeList=edgecycles{n};%获取第n回路各边
        cost_n=zeros(numel(edgeList),1);%存放第n回路各边的耗费
        for m=1:numel(edgeList)%遍历到第n个回路的第m条边
            cost_n(m)=aug_cost_Df.Edges.Weight(edgeList(m));%获取第n回路第m边耗费
        end
        edgecycles_cost(n)=sum(cost_n,"all");%第n回路各边的耗费和
    end
    GF.Edges.Weight
    %% 依据负回路调整流量图
    % 为缩短调试耗时，暂存前述环节工作结果（调试结束后，下行可删去）
    % load E:\科研\有效迂曲度开发\code\试验练习\0910.mat;
    Nega_edgecycle=edgecycles(edgecycles_cost<0);%获取其中负回路
    q=find(edgecycles_cost<0);
    flowMatrix2=zeros(size(aug_cost_Matrix));%用于记录调整后流量分布的连接矩阵
    % flowMatrix2记录的基本原则为：先对负回路各边进行调整，若某个边已再前述回路中调整过了
    % 则整个回路不纳入参考。直至完成所有副回路的调整。
    % 增流（费用）网络与GF边数目不同，所以只能靠点与点之间的联系
    for a=1:numel(Nega_edgecycle) %遍历至第k个负回路
        SEN=aug_Df.Edges{Nega_edgecycle{a},1};%第k个负回路各边的起/终点表
        
        %第k个负回路各边起点的在全部节点里的线性索引
        StartNode_id = find(ismember(table2array(aug_Df.Nodes),SEN(:,1)));
        %第k个负回路各边终点的在全部节点里的线性索引
        EndNode_id = find(ismember(table2array(aug_Df.Nodes),SEN(:,2)));
        %第k个负回路各边流量最小值作为该回路改动流量
        FlowVar_a=round(min(aug_Df.Edges{Nega_edgecycle{a},2},[],"all"));
        if all(flowMatrix2(StartNode_id,EndNode_id)==0,'all')%若该回路上各边均未被调整
            flowMatrix2(StartNode_id,EndNode_id)=FlowVar_a;
            flowMatrix2(EndNode_id,StartNode_id)=Inf;%为避免其反向边被更改，反向边设为Inf
        end
    end
    %最后flowMatrix非0但flowMatrix2为0的元素按照flowMatrix进行调整
    flowMatrix2(flowMatrix~=0 & flowMatrix2==0)=flowMatrix(flowMatrix~=0 &flowMatrix2==0);
    flowMatrix2(flowMatrix2==Inf)=0;
    GF= digraph(flowMatrix2,G.Nodes.Name);%依据新流量分布连接矩阵构建流量图
end
mf2=maxflow(GF,'in','out'); %至此，mf2为多次迭代后获得的基于最小阻力最大流量
%% 基于前述获得最大流量，推算渗透率

%% 基于前述获得最大流量，推算初始渗透率（加入实际单位换算）
% 说明：
% 1) GF / mf2 / flowMatrix2 中的流量当前视为“体素体积单位”
% 2) 像素尺寸 pixelSize = 6e-6 m/voxel
% 3) 流量统一换算到 m^3
% 4) 若阻力矩阵由体素尺度几何量计算得到，则同步换算到 SI 阻力
% 5) 最终按 Darcy 定律求初始渗透率 k0

%% ---------------------------
% 1. 基本物理参数
% ---------------------------
pixelSize = 3.4*1e-6;          % m/voxel
voxelVolume = pixelSize^3; % m^3/voxel^3

mu_argon  = 2.26e-5;       % Pa·s，氩气动力黏度（约 25 ℃）

% 若前面计算 Resistense 时用的是别的 viscosity，则这里做黏度修正
if ~exist('viscosity','var')
    warning('变量 viscosity 不存在，默认认为 Resistense 已按氩气黏度或同类黏度处理。');
    viscosity = mu_argon;
end

%% ---------------------------
% 2. 阻力矩阵换算到氩气 + 实际长度单位
% ---------------------------
% 假设 G_cost_Matrix 中的阻力仍基于体素尺度构造，
% 则需同时进行：
% (1) 黏度换算：乘 mu_argon / viscosity
% (2) 体积流量单位换算：除 voxelVolume
%
% 得到的 RMat_SI 满足：
%   DeltaP = RMat_SI * q_SI
%
RMat_SI = G_cost_Matrix * (mu_argon / viscosity) / voxelVolume;

%% ---------------------------
% 3. 提取最终流量矩阵，并换算到 SI 单位
% ---------------------------
if exist('flowMatrix2','var') && ~isempty(flowMatrix2)
    qMat_voxel = flowMatrix2;
else
    qMat_voxel = full(adjacency(GF, 'weighted'));
end

% 各边流量矩阵：由体素体积单位 -> m^3
qMat_SI = qMat_voxel * voxelVolume;

% 节点名称
nodeNames = string(G.Nodes.Name(:));
N = numel(nodeNames);

%% ---------------------------
% 4. 识别物理入口节点与物理出口节点
% ---------------------------
costEndNodes = string(G_cost.Edges.EndNodes);

% 与 'in' 相连的另一端 = 物理入口节点
maskInEdge = (costEndNodes(:,1)=="in") | (costEndNodes(:,2)=="in");
tmpIn = costEndNodes(maskInEdge,:);
physInNames = tmpIn(:,1);
physInNames(tmpIn(:,1)=="in") = tmpIn(tmpIn(:,1)=="in",2);
physInNames = unique(physInNames);

% 与 'out' 相连的另一端 = 物理出口节点
maskOutEdge = (costEndNodes(:,1)=="out") | (costEndNodes(:,2)=="out");
tmpOut = costEndNodes(maskOutEdge,:);
physOutNames = tmpOut(:,1);
physOutNames(tmpOut(:,1)=="out") = tmpOut(tmpOut(:,1)=="out",2);
physOutNames = unique(physOutNames);

inPhysIdx  = find(ismember(nodeNames, physInNames));
outPhysIdx = find(ismember(nodeNames, physOutNames));

if isempty(inPhysIdx) || isempty(outPhysIdx)
    error('未能识别物理入口或物理出口节点，请检查 G_cost.Edges.EndNodes 中 in/out 的连接。');
end

%% ---------------------------
% 5. 总流量 Q：由体素单位换算到 m^3
% ---------------------------
% 最大流结果 mf2 也视为体素体积单位
Q_total_voxel = mf2;
Q_total = Q_total_voxel * voxelVolume;   % m^3

% 用 GF 中 in / out 边再做一次校核
GFEndNodes = string(GF.Edges.EndNodes);
GFEdgeFlow_voxel = GF.Edges.Weight(:);
GFEdgeFlow = GFEdgeFlow_voxel * voxelVolume;   % m^3

Q_in_check  = sum(GFEdgeFlow( (GFEndNodes(:,1)=="in")  | (GFEndNodes(:,2)=="in")  ));
Q_out_check = sum(GFEdgeFlow( (GFEndNodes(:,1)=="out") | (GFEndNodes(:,2)=="out") ));

fprintf('Q_total_voxel     = %.8g voxel^3\n', Q_total_voxel);
fprintf('Q_total           = %.8e m^3\n', Q_total);
fprintf('Q_in_check        = %.8e m^3\n', Q_in_check);
fprintf('Q_out_check       = %.8e m^3\n', Q_out_check);

%% ---------------------------
% 6. 基于有流量内部边恢复节点压力场
%    方程：p_i - p_j = R_ij * q_ij
% ---------------------------
isPseudo = (nodeNames=="in") | (nodeNames=="out");

nodeFlowActivity = sum(qMat_SI,2) + sum(qMat_SI,1).';
activeNodeMask = (nodeFlowActivity > 0) & ~isPseudo;

% 出口物理节点压力固定为 0
fixedIdx = outPhysIdx(:);
unknownIdx = find(activeNodeMask);
unknownIdx = setdiff(unknownIdx, fixedIdx);

if isempty(unknownIdx)
    error('未知压力节点为空，无法恢复压力场。');
end

colMap = zeros(N,1);
colMap(unknownIdx) = 1:numel(unknownIdx);

Aeq = [];
beq = [];

for i = 1:N-1
    for j = i+1:N

        if isPseudo(i) || isPseudo(j)
            continue
        end
        if RMat_SI(i,j) == 0
            continue
        end

        % 净流量方向（SI）
        qnet = qMat_SI(i,j) - qMat_SI(j,i);
        if qnet == 0
            continue
        end

        if ~(activeNodeMask(i) || activeNodeMask(j) || ismember(i,fixedIdx) || ismember(j,fixedIdx))
            continue
        end

        row = zeros(1, numel(unknownIdx));
        rhs = RMat_SI(i,j) * qnet;

        if colMap(i) > 0
            row(colMap(i)) = row(colMap(i)) + 1;
        end
        if colMap(j) > 0
            row(colMap(j)) = row(colMap(j)) - 1;
        end

        Aeq = [Aeq; row];
        beq = [beq; rhs];
    end
end

if size(Aeq,1) < numel(unknownIdx)
    warning('压力恢复方程数少于未知数个数，结果可能不稳定。');
end

% 最小二乘恢复压力
p_unknown = Aeq \ beq;

Pnode = nan(N,1);
Pnode(fixedIdx) = 0;
Pnode(unknownIdx) = p_unknown;

remainIdx = find(~isPseudo & isnan(Pnode));
if ~isempty(remainIdx)
    fillVal = mean(Pnode(~isnan(Pnode) & ~isPseudo));
    Pnode(remainIdx) = fillVal;
end

%% ---------------------------
% 7. 总压差 DeltaP
% ---------------------------
Pin  = mean(Pnode(inPhysIdx),  'omitnan');
Pout = mean(Pnode(outPhysIdx), 'omitnan');
DeltaP = Pin - Pout;

if DeltaP <= 0
    warning('求得的 DeltaP <= 0，请检查流量方向、阻力矩阵或参考压力设置。');
end

fprintf('Pin              = %.8g Pa\n', Pin);
fprintf('Pout             = %.8g Pa\n', Pout);
fprintf('DeltaP           = %.8g Pa\n', DeltaP);

%% ---------------------------
% 8. 计算样本宏观尺寸（SI）
% ---------------------------
% 按你的设定：
% L = Z方向层数 × pixelSize
% A = X*Y像素数 × pixelSize^2
L = size(BWSKEL, 3) * pixelSize;                           % m
A = size(BWSKEL, 1) * size(BWSKEL, 2) * pixelSize^2;      % m^2

fprintf('pixelSize        = %.8e m/voxel\n', pixelSize);
fprintf('voxelVolume      = %.8e m^3/voxel^3\n', voxelVolume);
fprintf('L                = %.8e m\n', L);
fprintf('A                = %.8e m^2\n', A);

%% ---------------------------
% 9. 根据 Darcy 定律求初始渗透率
%    k0 = mu * L / A * (Q / DeltaP)
% ---------------------------
k0 = mu_argon * L / A * (Q_total / DeltaP);   % m^2

% 换算为 Darcy / mD
darcy_to_m2 = 9.869233e-13;
k0_D  = k0 / darcy_to_m2;
k0_mD = 1000 * k0_D;

fprintf('\n===== 初始渗透率结果（已做实际单位换算） =====\n');
fprintf('k0   = %.8e m^2\n', k0);
fprintf('k0   = %.8f D\n',  k0_D);
fprintf('k0   = %.8f mD\n', k0_mD);

%% ---------------------------
% 10. 若需要，同时输出“各分支流量”的 SI 版本
% ---------------------------
GF_Edges_Flow_SI = GFEdgeFlow;    % 单位 m^3（与当前网络流量单位对应）
% 若你后续已有明确时间尺度 dt，则可再除以 dt，得到 m^3/s

%% ---------------------------
% 11. 保存结果
% ---------------------------
PermeabilityResult.pixelSize      = pixelSize;
PermeabilityResult.voxelVolume    = voxelVolume;
PermeabilityResult.mu_argon       = mu_argon;

PermeabilityResult.Q_total_voxel  = Q_total_voxel;
PermeabilityResult.Q_total_m3     = Q_total;
PermeabilityResult.Q_in_m3        = Q_in_check;
PermeabilityResult.Q_out_m3       = Q_out_check;

PermeabilityResult.Pin            = Pin;
PermeabilityResult.Pout           = Pout;
PermeabilityResult.DeltaP         = DeltaP;

PermeabilityResult.L              = L;
PermeabilityResult.A              = A;

PermeabilityResult.k0_m2          = k0;
PermeabilityResult.k0_D           = k0_D;
PermeabilityResult.k0_mD          = k0_mD;

PermeabilityResult.Pnode          = Pnode;
PermeabilityResult.qMat_SI        = qMat_SI;
PermeabilityResult.RMat_SI        = RMat_SI;
PermeabilityResult.GF_Edges_Flow_SI = GF_Edges_Flow_SI;