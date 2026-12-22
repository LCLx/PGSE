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
	void GetSeeds(bool requireBoth=false);  //找到种子节点;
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
//requireBoth为false时，度“或”权值不小于平均值即可（原代码的做法）；
//为true时，度“且”权值都要大于平均值（论文式3.9、3.10）;
void Graph::GetSeeds(bool requireBoth)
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
		const double degree = m_NodeArray[i]->m_iDegree;
		const bool isSeed = requireBoth ? (degree > Ave_Degree && weights[i] > Ave_AF)
		                                : (degree >= Ave_Degree || weights[i] >= Ave_AF);
		if (isSeed)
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
	std::vector<int> local(m_NodeArray.size(),-1);              //节点在当前团中的序号
	for (size_t i=0;i<m_ComplexArray.size();i++)
	{
		std::vector<Node*>& nodes = m_ComplexArray[i].m_CliqueNodes;
		for (Arc* pArc = nodes[0]->m_pFirst; pArc != NULL; pArc = pArc->m_pNextArc)
			nodes.push_back(pArc->m_pNodeTo);

		//先取出团内部的边，之后每次重算权重时不必再扫描节点的全部边
		const size_t n = nodes.size();
		std::vector<std::vector<std::pair<int,double> > > inner(n);
		for (size_t j=0;j<n;j++)
			local[nodes[j]->m_iNode] = (int)j;
		for (size_t j=0;j<n;j++)
		{
			for (Arc* pArc = nodes[j]->m_pFirst; pArc != NULL; pArc = pArc->m_pNextArc)
			{
				if (local[pArc->m_iNodeTo] >= 0)
					inner[j].push_back(std::make_pair(local[pArc->m_iNodeTo],pArc->m_fWeight));
			}
		}
		for (size_t j=0;j<n;j++)
			local[nodes[j]->m_iNode] = -1;

		std::vector<char> kept(n,1);
		size_t size = n;
		while (size > 2)
		{
			double total = 0.0;             //团内权重和，每条边算两次
			double minWeight = 0.0;
			int minNode = -1;               //团内权重最小的节点
			for (size_t j=0;j<n;j++)
			{
				if (!kept[j])
					continue;
				double weight = 0.0;
				for (size_t k=0;k<inner[j].size();k++)
				{
					if (kept[inner[j][k].first])
					{
						weight += inner[j][k].second;
						total += inner[j][k].second;
					}
				}
				if (minNode < 0 || weight < minWeight)
				{
					minNode = (int)j;
					minWeight = weight;
				}
			}
			if (total/(size*(size-1)) >= inf)
				break;
			kept[minNode] = 0;
			size--;
		}
		std::vector<Node*> remaining;
		for (size_t j=0;j<n;j++)
		{
			if (kept[j])
				remaining.push_back(nodes[j]);
		}
		nodes.swap(remaining);
	}
}

//第二次扩展，即外核扩展：把吸引力大于outf的邻居加入团。所有邻居都相对于扩展前的团计算;
void Graph::GetSecondExtension(double outf)
{
	std::vector<Contact> contacts(m_NodeArray.size());
	std::vector<char> found(m_NodeArray.size(),0);
	for (size_t i=0;i<m_ComplexArray.size();i++)
	{
		std::vector<Node*>& nodes = m_ComplexArray[i].m_CliqueNodes;
		const double n = (double)nodes.size();
		MarkClique(m_ComplexArray[i],true);
		const double total = UpdateInnerWeights(m_ComplexArray[i]);
		std::vector<Node*> candidates;          //与团直接相连的团外节点
		for (size_t j=0;j<nodes.size();j++)
		{
			for (Arc* pArc = nodes[j]->m_pFirst; pArc != NULL; pArc = pArc->m_pNextArc)
			{
				Node* node = pArc->m_pNodeTo;
				if (node->m_bMarked)
					continue;
				if (!found[node->m_iNode])
				{
					found[node->m_iNode] = 1;
					contacts[node->m_iNode] = Contact();
					candidates.push_back(node);
				}
				contacts[node->m_iNode].Add(nodes[j]->AF,pArc->m_fWeight);
			}
		}
		MarkClique(m_ComplexArray[i],false);
		for (size_t j=0;j<candidates.size();j++)
		{
			const int id = candidates[j]->m_iNode;
			found[id] = 0;
			if (getPH(contacts[id],n,total) > outf)
				nodes.push_back(candidates[j]);
		}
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
