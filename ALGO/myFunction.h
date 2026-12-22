//约定：调用下列函数前，用MarkClique(clique,true)标记团内节点，用完后再取消标记。
//这样判断“节点是否在团内”只需查看m_bMarked，不必每次遍历整个团。

void MarkClique(const Clique& clique, bool mark)
{
	for (size_t i=0;i<clique.m_CliqueNodes.size();i++)
		clique.m_CliqueNodes[i]->m_bMarked = mark;
}

double getAdjEdges(const Node* mNode)//获取mNode与被标记的团之间的权重和
{
	double weight = 0.0;
	for (Arc* pArc = mNode->m_pFirst; pArc != NULL; pArc = pArc->m_pNextArc)
	{
		if (pArc->m_pNodeTo->m_bMarked)
			weight += pArc->m_fWeight;
	}
	return weight;
}

//计算团内每个节点的内部权重和，存入AF；返回所有AF之和（每条边算两次），即式3.14的分子;
double UpdateInnerWeights(const Clique& clique)
{
	double total = 0.0;
	for (size_t i=0;i<clique.m_CliqueNodes.size();i++)
	{
		Node* node = clique.m_CliqueNodes[i];
		node->AF = 0.0;
		for (Arc* pArc = node->m_pFirst; pArc != NULL; pArc = pArc->m_pNextArc)
		{
			if (pArc->m_pNodeTo->m_bMarked)
			{
				node->AF += pArc->m_fWeight;
				total += pArc->m_fWeight;
			}
		}
	}
	return total;
}

int FindMinVectorWeightNode(const Clique& clique)//团内权重(AF)最小的节点在向量中的序号;
{
	int index = 0;
	for (size_t i=1;i<clique.m_CliqueNodes.size();i++)
	{
		if (clique.m_CliqueNodes[i]->AF < clique.m_CliqueNodes[index]->AF)
			index = (int)i;
	}
	return index;
}

//蛋白质吸引力，论文式3.12、3.13、3.15。需先标记团并调用UpdateInnerWeights，innerTotal为其返回值。
//每个团内节点v恰好贡献一次 AF(v)*w(v,i)/r^2，最后统一除以n(n-1)：
//  有直接边：w为边权，r=1；无直接边：w为(i与团的权重和)/n，r=2。
//旧版本把对团的遍历和归一化放在了“i的每条边”的循环里，结果依赖于边在文件中的顺序。
double getPH(const Node* mNode, const Clique& clique, double innerTotal)
{
	const double n = (double)clique.m_CliqueNodes.size();
	if (n < 2)
		return 0.0;
	double direct = 0.0;        //有直接边的节点的贡献
	double directInner = 0.0;   //有直接边的节点的AF之和
	double adjacent = 0.0;      //i与团的权重和
	for (Arc* pArc = mNode->m_pFirst; pArc != NULL; pArc = pArc->m_pNextArc)
	{
		const Node* v = pArc->m_pNodeTo;
		if (v->m_bMarked)
		{
			direct += v->AF*pArc->m_fWeight;
			directInner += v->AF;
			adjacent += pArc->m_fWeight;
		}
	}
	const double indirect = (innerTotal-directInner)*adjacent/(4*n);
	return (direct+indirect)/(n*(n-1));
}
