class Graph          //用邻接列表表示的图结构;
{
public:
	std::vector<Node*>	 m_NodeArray;           //节点向量;
	int					 m_nNumEdges;
	std::vector<Clique> m_ComplexArray;         //候选的种子集合;
public:
	Graph() : m_nNumEdges(0) {}
	~Graph()
	{
		for (size_t i=0;i<m_NodeArray.size();i++)
			delete m_NodeArray[i];
	}
	void LoadGraphFromRawGraph(const GraphLoader& rawGraph);//根据边逐渐构建图;
	void GetSeeds();                        //找到种子节点;
	void GetFirstExtension(double inf);     //第一层扩展;
	void GetSecondExtension(double outf);   //第二层扩展;
	void FilterClique();
	bool outPutComplex(const char* scFileName) const;
private:
	Graph(const Graph&);                    //图拥有节点，禁止拷贝
	Graph& operator=(const Graph&);
	Node* GetNode(const string& name);
	std::map<string,Node*> m_NodeByName;
};

Node* Graph::GetNode(const string& name)     //按名称查找节点，不存在时创建;
{
	Node*& node = m_NodeByName[name];
	if (node == NULL)
	{
		node = new Node((int)m_NodeArray.size(),name);
		m_NodeArray.push_back(node);
	}
	return node;
}

void Graph::LoadGraphFromRawGraph(const GraphLoader& rawGraph)
{
	for (size_t i=0;i<rawGraph.m_RawGraph.size();i++)
	{
		const GraphArc& arc = rawGraph.m_RawGraph[i];
		Node* from = GetNode(arc.m_szFrom);
		Node* to = GetNode(arc.m_szTo);
		from->InsertArc(to,arc.m_fWeight);
		from->m_iDegree++;
		to->InsertArc(from,arc.m_fWeight);
		to->m_iDegree++;
	}
	m_nNumEdges = rawGraph.m_nArcs;
}

//此函数是得到了候选的种子集合;
//注意：论文式3.9、3.10要求度“且”权值大于平均值，这里沿用原代码的“或”（README中的结果基于此）;
void Graph::GetSeeds()
{
	m_ComplexArray.clear();
	double Ave_Degree = 0.0;
	double Ave_AF = 0.0;
	std::vector<double> weights(m_NodeArray.size(),0.0);
	for (size_t i=0;i<m_NodeArray.size();i++)
	{
		Ave_Degree += m_NodeArray[i]->m_iDegree;
		for (Arc* pArc = m_NodeArray[i]->m_pFirst; pArc != NULL; pArc = pArc->m_pNextArc)
		{
			weights[i] += pArc->m_fWeight;
			Ave_AF += pArc->m_fWeight;
		}
	}
	Ave_Degree /= m_NodeArray.size();           //平均度
	Ave_AF /= m_NodeArray.size();               //平均权重

	for (size_t i=0;i<m_NodeArray.size();i++)
	{
		if (m_NodeArray[i]->m_iDegree >= Ave_Degree || weights[i] >= Ave_AF)
		{
			Clique clique((int)m_ComplexArray.size());
			clique.m_CliqueNodes.push_back(m_NodeArray[i]);
			m_ComplexArray.push_back(clique);
		}
	}
}

//第一次扩展，即内核扩展：加入种子的所有邻居，再不断删除团内权重最小的节点，直到密度（式3.14）不小于inf;
void Graph::GetFirstExtension(double inf)
{
	for (size_t i=0;i<m_ComplexArray.size();i++)
	{
		Clique& clique = m_ComplexArray[i];
		for (Arc* pArc = clique.m_CliqueNodes[0]->m_pFirst; pArc != NULL; pArc = pArc->m_pNextArc)
			clique.m_CliqueNodes.push_back(pArc->m_pNodeTo);

		MarkClique(clique,true);
		double total = UpdateInnerWeights(clique);
		while (clique.m_CliqueNodes.size() > 2 &&
		       total/(clique.m_CliqueNodes.size()*(clique.m_CliqueNodes.size()-1)) < inf)
		{
			int m = FindMinVectorWeightNode(clique);
			clique.m_CliqueNodes[m]->m_bMarked = false;
			clique.m_CliqueNodes.erase(clique.m_CliqueNodes.begin()+m);
			total = UpdateInnerWeights(clique);
		}
		MarkClique(clique,false);
	}
}

//第二次扩展，即外核扩展：把吸引力大于outf的邻居加入团。所有邻居都相对于扩展前的团计算;
void Graph::GetSecondExtension(double outf)
{
	for (size_t i=0;i<m_ComplexArray.size();i++)
	{
		Clique& clique = m_ComplexArray[i];
		MarkClique(clique,true);
		const double total = UpdateInnerWeights(clique);
		std::set<Node*> visited;
		std::vector<Node*> accepted;
		for (size_t j=0;j<clique.m_CliqueNodes.size();j++)
		{
			for (Arc* pArc = clique.m_CliqueNodes[j]->m_pFirst; pArc != NULL; pArc = pArc->m_pNextArc)
			{
				Node* node = pArc->m_pNodeTo;
				if (node->m_bMarked || !visited.insert(node).second)
					continue;
				if (getPH(node,clique,total) > outf)
					accepted.push_back(node);
			}
		}
		MarkClique(clique,false);
		clique.m_CliqueNodes.insert(clique.m_CliqueNodes.end(),accepted.begin(),accepted.end());
	}
}

//按大小降序，删除被更大的团完全包含、或重复率（式3.16）大于tvOverlap的团。
//注意：论文写的是合并P∪Q，这里沿用原代码的做法，只保留较大的团;
void Graph::FilterClique()
{
	sort(m_ComplexArray.begin(),m_ComplexArray.end(),CompCliqueSizeDcend());
	for (size_t i=0;i<m_ComplexArray.size();i++)
	{
		const Clique& larger = m_ComplexArray[i];
		if (!larger.mark)
			continue;
		MarkClique(larger,true);
		for (size_t j=i+1;j<m_ComplexArray.size();j++)
		{
			Clique& smaller = m_ComplexArray[j];
			if (!smaller.mark)
				continue;
			double shared = 0;
			for (size_t k=0;k<smaller.m_CliqueNodes.size();k++)
				shared += smaller.m_CliqueNodes[k]->m_bMarked;
			const double mi = (double)larger.m_CliqueNodes.size();
			const double mj = (double)smaller.m_CliqueNodes.size();
			if (shared == mj || shared*shared/(mi*mj) > tvOverlap)
				smaller.mark = false;
		}
		MarkClique(larger,false);
	}
}

//输出格式：每行一个复合物，蛋白质名称以制表符分隔，只输出至少3个蛋白质的复合物;
bool Graph::outPutComplex(const char* scFileName) const
{
	std::ofstream OutFile(scFileName);
	for (size_t i=0;i<m_ComplexArray.size();i++)
	{
		const Clique& clique = m_ComplexArray[i];
		if (!clique.mark || clique.m_CliqueNodes.size() < 3)
			continue;
		for (size_t j=0;j<clique.m_CliqueNodes.size();j++)
			OutFile<<clique.m_CliqueNodes[j]->m_szName<<'\t';
		OutFile<<'\n';
	}
	OutFile.close();
	if (!OutFile)
	{
		std::cerr<<"can not write "<<scFileName<<std::endl;
		return false;
	}
	return true;
}
