//约定：调用下列函数前，用MarkClique(clique,true)标记团内节点，用完后再取消标记。
//这样判断“节点是否在团内”只需查看m_bMarked，不必每次遍历整个团。

void MarkClique(const Clique& clique, bool mark)
{
	for (size_t i=0;i<clique.m_CliqueNodes.size();i++)
		clique.m_CliqueNodes[i]->m_bMarked = mark;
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

//团外节点i与团的联系，由团内每个与i直接相连的节点v累加得到;
struct Contact
{
	double direct;        //AF(v)*w(v,i)之和
	double directInner;   //AF(v)之和
	double adjacent;      //w(v,i)之和，即i与团的权重和
	Contact() : direct(0), directInner(0), adjacent(0) {}
	void Add(double inner, double weight)
	{
		direct += inner*weight;
		directInner += inner;
		adjacent += weight;
	}
};

//蛋白质吸引力，论文式3.12、3.13、3.15。n为团的节点数，innerTotal为UpdateInnerWeights的返回值。
//每个团内节点v恰好贡献一次 AF(v)*w(v,i)/r^2，最后统一除以n(n-1)：
//  有直接边：w为边权，r=1；无直接边：w为(i与团的权重和)/n，r=2。
//旧版本把对团的遍历和归一化放在了“i的每条边”的循环里，结果依赖于边在文件中的顺序。
double getPH(const Contact& contact, double n, double innerTotal)
{
	if (n < 2)
		return 0.0;
	const double indirect = (innerTotal-contact.directInner)*contact.adjacent/(4*n);
	return (contact.direct+indirect)/(n*(n-1));
}
