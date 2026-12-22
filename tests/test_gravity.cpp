//Regression tests: gravity in thesis figure 3-3 is 0.3005, whatever the edge order or unrelated edges.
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
    Contact contact;
    for (Arc* arc = e->m_pFirst; arc != NULL; arc = arc->m_pNextArc)
        if (arc->m_pNodeTo->m_bMarked)
            contact.Add(arc->m_pNodeTo->AF,arc->m_fWeight);
    return getPH(contact,(double)c.m_CliqueNodes.size(),total);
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

    //Full second extension: e joins only when the threshold is below its gravity, 0.3005
    for (int joined=0;joined<2;joined++)
    {
        const char* path = "build/test_network.txt";
        { ofstream f(path); f<<"e d .7\ne c .8\n"<<clique; }
        GraphLoader raw(path);
        remove(path);
        Graph g;
        g.LoadGraphFromRawGraph(raw);
        Clique c(0);
        for (size_t i=0;i<g.m_NodeArray.size();i++)
            if (g.m_NodeArray[i]->m_szName != "e") c.m_CliqueNodes.push_back(g.m_NodeArray[i]);
        g.m_ComplexArray.push_back(c);
        g.GetSecondExtension(joined ? 0.300 : 0.301);
        Check(g.m_ComplexArray[0].m_CliqueNodes.size()==(joined?5u:4u),
              joined?"e joins below its gravity":"e stays out above its gravity");
    }
    //Mean degree 1.5, mean weight 2.4: h and q pass both conditions, c and p only the weight
    {
        const char* path = "build/test_network.txt";
        { ofstream f(path); f<<"h a .5\nh b .5\nh c 3\nh d .5\np q 5\nq r .1\n"; }
        GraphLoader raw(path);
        remove(path);
        Graph g;
        g.LoadGraphFromRawGraph(raw);
        g.GetSeeds();
        const size_t either = g.m_ComplexArray.size();
        g.GetSeeds(true);
        const size_t both = g.m_ComplexArray.size();
        Check(either==4,"seeds with a high degree or a high weight");
        Check(both==2,"seeds with a high degree and a high weight");
    }
    return failures != 0;
}
