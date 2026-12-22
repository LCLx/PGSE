//回归测试：论文图3-3的吸引力应为0.3005，且不受边的顺序和无关边影响;
#include "../ALGO/PGSE.h"
#include <cmath>
#include <cstdio>

static int failures = 0;
static void Check(bool ok, const string& what)
{
    cout<<(ok?"ok   ":"FAIL ")<<what<<endl;
    failures += !ok;
}

static double GravityOfE(const string& text, int& edges)
{
    const char* path = "build/test_network.txt";
    { ofstream f(path); f<<text; }
    GraphLoader raw(path);
    remove(path);
    edges = raw.m_nArcs;
    Graph g;
    g.LoadGraphFromRawGraph(raw);
    Clique c(0);
    Node* e = NULL;
    for (size_t i=0;i<g.m_NodeArray.size();i++)
    {
        const string& name = g.m_NodeArray[i]->m_szName;
        if (name == "e") e = g.m_NodeArray[i];
        else if (name != "x") c.m_CliqueNodes.push_back(g.m_NodeArray[i]);
    }
    MarkClique(c,true);
    const double total = UpdateInnerWeights(c);
    return getPH(e,c,total);
}

int main()
{
    const string clique = "a d .7\na b .6\nb d .5\na c .8\nb c .7\nc d .8\n";
    const double expected = 3.605625/12;    //0.3005
    int edges;
    Check(fabs(GravityOfE(clique+"e d .7\ne c .8\n",edges)-expected)<1e-9,"figure 3-3 = 0.3005");
    Check(edges==8,"trailing newline does not duplicate the last edge");
    Check(fabs(GravityOfE("e c .8\ne d .7\n"+clique,edges)-expected)<1e-9,"edge order does not matter");
    Check(fabs(GravityOfE("e x .1\n"+clique+"e d .7\ne c .8",edges)-expected)<1e-9,"edge outside the clique does not matter");
    Check(fabs(GravityOfE(clique+"e d .7\ne c .8\nc e .8\ne e 1\n",edges)-expected)<1e-9 && edges==8,"duplicate edges and self loops are ignored");
    return failures != 0;
}
