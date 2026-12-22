//
//  main.cpp
//  ALGO
//
//  Created by LCL on 2017/1/24.
//  Copyright © 2017年 LCL. All rights reserved.
//

#include "PGSE.h"

static bool ParseList(const char* text, vector<double>& values)    //解析逗号分隔的数值
{
    istringstream in(text);
    string item;
    while (getline(in,item,','))
    {
        istringstream number(item);
        double value;
        if (!(number>>value) || !number.eof())
            return false;
        values.push_back(value);
    }
    return !values.empty();
}

int main(int argc,char **argv)
{
    vector<double> infs, outfs;
    const string seeds = argc == 6 ? argv[5] : "or";
    if (argc < 5 || argc > 6 || (seeds != "or" && seeds != "and") || !ParseList(argv[3],infs) || !ParseList(argv[4],outfs))
    {
        cerr<<"usage: "<<argv[0]<<" <network> <output prefix> <Tin,...> <Tout,...> [or|and]\n"
            <<"example: "<<argv[0]<<" ecc.txt out/ecc 0.3,0.4 0.1,0.2\n"
            <<"writes <output prefix>_<Tin>_<Tout>.txt for every pair\n"
            <<"or|and: a seed needs a high degree OR (default) / AND a high weight"<<endl;
        return 2;
    }
    GraphLoader raw;
    if (!raw.LoadGraphFromFile(argv[1]))
        return 1;
    if (raw.m_nArcs == 0)
    {
        cerr<<"no edges in "<<argv[1]<<endl;
        return 1;
    }
    Graph graph;
    graph.LoadGraphFromRawGraph(raw);
    for (size_t i=0;i<infs.size();i++)
    {
        graph.GetSeeds(seeds == "and");
        graph.GetFirstExtension(infs[i]);
        const vector<Clique> cores = graph.m_ComplexArray;     //同一个Tin的内核可供所有Tout复用
        for (size_t j=0;j<outfs.size();j++)
        {
            graph.m_ComplexArray = cores;
            graph.GetSecondExtension(outfs[j]);
            graph.FilterClique();
            ostringstream name;
            name<<argv[2]<<'_'<<infs[i]<<'_'<<outfs[j]<<".txt";
            if (!graph.outPutComplex(name.str().c_str()))
                return 1;
        }
    }
    return 0;
}
