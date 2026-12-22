class Node;

class Arc
{
public:
    string m_iNodeToName;
    int m_iNodeTo;
    double m_fWeight;
    Arc* m_pNextArc;
    Node* m_pNodeTo;    //指向的节点
public:
    Arc()
    {
        m_pNextArc = NULL;
        m_pNodeTo = NULL;
    }
    Arc(Node* pNodeTo,string iNodeToName,int iNodeTo, double fWeight, Arc* pNextArc)
    {
        m_pNodeTo = pNodeTo;
        m_iNodeToName=iNodeToName;  //指向节点的名称
        m_iNodeTo = iNodeTo;        //指向节点的ID
        m_fWeight = fWeight;        //权重
        m_pNextArc = pNextArc;      //下一条边，这里使用的数据结构为链表
    }
};

class Node
{
public:
    bool	m_bMarked;      //节点标志;
    int		m_iNode;        //节点编号;
    string	m_szName;       //节点名称;
    int		m_iDegree;      //节点度;
    Arc*	m_pFirst;       //与节点相连的第一条边;
    int		m_iComplex;     //当前所属Complex;
    double AF;              //在当前团内的权重和;
    
public:
    Node()
    {
        AF=0;
        m_iNode=0;
        m_pFirst=0;
        m_iDegree=0;
        m_bMarked=false;
        m_iComplex=0;
    }
    Node(int iNode,string szName)
    {
        AF=0;
        m_szName=szName;
        m_iNode=iNode;
        m_pFirst=0;
        m_iDegree=0;
        m_bMarked=false;
        m_iComplex=0;
    }
    Node(string szName)
    {
        AF=0;
        m_szName=szName;
        m_iNode=0;
        m_pFirst=0;
        m_iDegree=0;
        m_bMarked=false;
        m_iComplex=0;
    }
    ~Node()
    {
        while(m_pFirst)             //释放整条边链表，而不只是第一条边
        {
            Arc* next=m_pFirst->m_pNextArc;
            delete m_pFirst;
            m_pFirst=next;
        }
    }
    void InsertArc(Node* to,double fWeight)
    {
        Arc* newArc=new Arc(to,to->m_szName,to->m_iNode,fWeight,m_pFirst);//类似于链表头插入法
        m_pFirst=newArc;
    }
};

class Clique//团类;
{
public:
    std::vector<Node*>	m_CliqueNodes;  //团的节点向量;
    bool mark ;
    int m_CliqueNodesID;                //团编号
    int NodeNum;
    double os;
public:
    Clique(){
    }
    Clique(int CliqueNodesID)
    {
        m_CliqueNodesID = CliqueNodesID;
        NodeNum=0;
        mark = true;
    }
};

class GraphArc      //这里表示图的边的类
{
public:
    string m_szFrom;    //出发点
    string m_szTo;      //达到点
    double m_fWeight;   //权值
    bool arcMark;
public:
    GraphArc()
    {
        m_fWeight = 1.0f;
        arcMark = false;
    }
    GraphArc(string szFrom, string szTo,double fWeight,bool Arcmark)
    {
        m_szFrom=szFrom;
        m_szTo=szTo;
        m_fWeight = fWeight;
        arcMark = Arcmark;
    }
};

class GraphLoader
{
public:
    std::vector<GraphArc>  m_RawGraph;  //初始的边的数据保存在这里;
    int m_nArcs;                        //边的个数，即蛋白质之间有多少条关系;
    
public:
    GraphLoader()
    {
        m_nArcs = 0;
    }
    GraphLoader(const char* szFileName)
    {
        m_nArcs = 0;
        LoadGraphFromFile(szFileName);
    }
    //每行格式：蛋白质A 蛋白质B [权值]，没有权值时取1。自环和重复边（包括A-B与B-A）会被忽略;
    bool LoadGraphFromFile(const char* szFileName)
    {
        m_RawGraph.clear();
        m_nArcs = 0;
        std::ifstream InFile(szFileName);
        if (!InFile)
        {
            std::cerr<<"can not open the file "<<szFileName<<std::endl;
            return false;
        }
        std::set<std::pair<string,string> > seen;
        string line;
        while(std::getline(InFile,line))    //按行读取，避免while(!eof())把最后一条边读两遍
        {
            std::istringstream fields(line);
            GraphArc arc;
            if(!(fields>>arc.m_szFrom>>arc.m_szTo))
                continue;
            string weight;
            if(fields>>weight)
            {
                std::istringstream w(weight);
                if(!(w>>arc.m_fWeight))
                {
                    std::cerr<<"bad weight, line skipped: "<<line<<std::endl;
                    continue;
                }
            }
            if(arc.m_szFrom==arc.m_szTo)
                continue;
            if(!seen.insert(std::minmax(arc.m_szFrom,arc.m_szTo)).second)
                continue;
            m_RawGraph.push_back(arc);
        }
        m_nArcs = (int)m_RawGraph.size();
        return true;
    }
};

class CompCliqueSizeDcend  //降序
{  
public:  
    bool operator ()(const  Clique& stItem1, const  Clique& stItem2)  
    {  
        return stItem1.m_CliqueNodes.size() > stItem2.m_CliqueNodes.size();  
    }  
};
