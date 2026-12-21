#include "outliers.h"
#include "dating.h"
#include "estimate_root.h"

bool calculateOutliers(Pr* & pr,Node** & nodes,bool verbose){
  pr->outlier.clear();
  if (pr->estimate_root=="k"){
      cout<<"Estimating the root position on the branch defined by given outgroups ..."<<endl;
      vector<int>::iterator iter=nodes[0]->suc.begin();
      int s1=(*iter);
      iter++;
      int s2=(*iter);
      double br=nodes[s1]->B+nodes[s2]->B;
      nodes[s1]->V=variance(pr,br);
      nodes[s2]->V=nodes[s1]->V;
      with_constraint_active_set_lambda_multirates(true,br,pr,nodes,true);
  }
  else if (pr->estimate_root!=""){
    int r=0;
    double br=0;
    if (pr->rttRoot){
      cout<<"Estimating the root by root-to-tip regression (residual minimisation) ..."<<endl;
      r = estimate_root_rtt_residual(pr,nodes,-1,true);
    } else if (pr->estimate_root.compare("l")==0){//improve locally the root around the given root
      cout<<"Estimating the root position locally around the given root ..."<<endl;
      r=estimate_root_with_constraint_local_rooted(pr,nodes);
    } else if (pr->estimate_root.compare("a")==0){
      //forget the given root and re-estimate the position of the root over all branhces using fast method
      //cout<<"Estimating the root position on all branches using fast method ..."<<endl;
      r=estimate_root_with_constraint_fast_rooted(pr,nodes);
    } else{ //forget the given root and re-estimate the position of the root over all branches
      cout<<"Estimating the root position on all branches ..."<<endl;
      r=estimate_root_with_constraint_rooted(pr,nodes);
    }
    Node** nodes_new = cloneLeaves(pr,nodes,0);
    vector<int>::iterator iter=nodes[0]->suc.begin();
    int s1=(*iter);
    iter++;
    int s2=(*iter);
    for (int i=pr->nbINodes; i<=pr->nbBranches; i++) {
      nodes_new[i]->status=nodes[i]->status;
    }
    reroot_rootedtree(br,r,s1,s2,pr,nodes,nodes_new);
    nodes = nodes_new;
  }
  vector<double> dates;
  vector<int> index;
  bool both = false;
  vector<int> ignoredNodes;
  vector<int> tab(pr->nbBranches+1,-1);
  int count=0;
  for (int i=0;i<=pr->nbBranches;i++) {
    if (nodes[i]->type == 'p'){
      dates.push_back(nodes[i]->D);
      tab[count] = i;
      count ++;
    }
    if (nodes[i]->type == 'b'){
      both = true;
      dates.push_back((nodes[i]->lower+nodes[i]->upper)/2);
      tab[count] = i;
      count ++;
    }
    if (nodes[i]->type == 'u' || nodes[i]->type == 'l'){
      ignoredNodes.push_back(i);
    }
  }
  if (verbose && ignoredNodes.size()>0){
    cout<<"Ignore the nodes that only have upper/lower values in estimating outliers: ";
    std::ostringstream oss;
    oss<<" - The following nodes only have upper/lower values, so were ignored in estimating outliers: ";
    for (int i = 0; i<ignoredNodes.size();i++){
      cout<<nodes[ignoredNodes[i]]->L<<" ";
      oss<<nodes[ignoredNodes[i]]->L<<" ";
    }
    cout<<"\n";
    oss<<"\n";
    pr->warningMessage.push_back(oss.str());
  }
  for (int i=0;i<dates.size();i++){
    index.push_back(i);
  }
  int m = pr->m;
  if ((m +1) > index.size()){
    m = index.size() - 1;
    if (m<2){
      cout<<"Ignore estimating outliers: the temporal constraints provided are not enough, or conflict."<<endl;
      std::ostringstream oss;
      oss<<"- Ignore estimating outliers: the temporal constraints provided are not enough, or conflict.\n";
      pr->warningMessage.push_back(oss.str());
      return false;
    }
  }
  vector<int>* pack = new vector<int>[m];
  int rest = (index.size() % m);
  int div = (int)(index.size()/m);
  for (int i=0; i<rest;i++){
    for (int j=0;j<(div+1);j++){
      pack[i].push_back((div+1)*i+j);
    }
  }
  for (int i=rest;i<m;i++){
    for (int j=0;j<div;j++){
      pack[i].push_back(div*i+j+rest);
    }
  }
  vector<int>* samples = new vector<int>[index.size()];        
  for (int i = 0; i< index.size();i++){
    for (int j=0; j < m;j++){
      int start_pack = pack[j][0];
      int end_pack = pack[j][pack[j].size()-1];
      int a = start_pack + rand() % (end_pack - start_pack + 1);  
      samples[i].push_back(a);
    }
  }
  bool givenRate = pr->givenRate[0];
  bool consistent;
  pr->outlier = outliers_rooted(pr,nodes,samples,dates,tab,false,both,consistent);
  if (!consistent) return false;
  pr->givenRate[0] = givenRate;
  if (pr->outlier.size()>0){
    cout<<"Set "<<pr->outlier.size()<<" outliers to unknown date: ";
    for (int i=0;i<pr->outlier.size();i++){
      cout<<(nodes[pr->outlier[i]]->L).c_str()<<" ";
    }
    cout<<endl;
    std::ostringstream oss;
    oss<<"- "<<pr->outlier.size()<<" outlier dates were set to unknown and re-estimate\n";
    pr->resultMessage.push_back(oss.str());
    //bool bl = remove_outlier_nodes(pr,nodes);
    set_outlier_unknown(pr,nodes);
    /*if (!bl) {
      std::ostringstream oss;
      cout<<"!!! Removing outliers make root lost."<<endl;
      oss<<"- Removing outliers make root lost.\n"<<endl;
      pr->warningMessage.push_back(oss.str());
    }*/
  }
  else{
    std::ostringstream oss;
    oss<<"- There is not any outlier date.\n";
    pr->resultMessage.push_back(oss.str());
  }
  delete[] samples;
  return true;
}


bool remove_one_tip(Pr* pr,Node** nodes,int t,int* &tab){//return false if remove outlier tip would remove the root
  tab[t] = -1;
  int p = nodes[t]->P;
  vector<int> suct;
  bool bl = true;
  for (int i=0;i<nodes[p]->suc.size();i++){
    int ps = nodes[p]->suc[i];
    if (ps!=t) {
      suct.push_back(ps);
    }
  }
  if (suct.size()==1){
    int sibling_t = suct[0];
    if (p==0 && (nodes[sibling_t]->suc.size()==2 || pr->estimate_root=="" || pr->estimate_root=="k")) {
      tab[sibling_t] = -1;
      nodes[0]->L = nodes[sibling_t]->L;
      nodes[0]->V = nodes[sibling_t]->V;
      nodes[0]->type = nodes[sibling_t]->type;
      nodes[0]->lower = nodes[sibling_t]->lower;
      nodes[0]->upper = nodes[sibling_t]->upper;
      nodes[0]->D = nodes[sibling_t]->D;
      nodes[0]->rateGroup = nodes[sibling_t]->rateGroup;
      nodes[0]->status = nodes[sibling_t]->status;
      nodes[0]->suc.clear();
      for (int i=0;i<nodes[sibling_t]->suc.size();i++){
        nodes[nodes[sibling_t]->suc[i]]->P = 0;
        nodes[0]->suc.push_back(nodes[sibling_t]->suc[i]);
      }
      bl = false;
    } else if (p==0){
      int s = nodes[sibling_t]->suc[0];
      double br=nodes[s]->B;
      nodes[s]->B=br/2;
      nodes[sibling_t]->B=br/2;
      nodes[s]->P=0;
      nodes[sibling_t]->P=0;
      nodes[sibling_t]->suc.erase(nodes[sibling_t]->suc.begin());
      nodes[0]->suc.clear();
      nodes[0]->suc.push_back(sibling_t);
      nodes[0]->suc.push_back(s);
    }
    else {
      tab[p] = -1;
      if (p>0){
        int pp = nodes[p]->P;
        nodes[sibling_t]->B = nodes[sibling_t]->B + nodes[p]->B;
        nodes[sibling_t]->P = pp;
        vector<int> sucpp;
        sucpp.push_back(sibling_t);
        for (int i=0;i<nodes[pp]->suc.size();i++){
          int ps = nodes[pp]->suc[i];
          if (ps!=p) sucpp.push_back(ps);
        }
        nodes[pp]->suc = sucpp;
        if (nodes[p]->type!='n'){
          nodes[sibling_t]->addConstraintOfP(nodes[p]);
          nodes[pp]->addConstraintOfS(nodes[p]);
        }
      }
      else{
        nodes[sibling_t]->P = -1;
      }
    }
  } else{
    nodes[p]->suc = suct;
  }
  return bl;
}


void shift_node_id(Pr* &pr,Node** &nodes,int* &tab){
  int shift = 0;
  int inodes_shift=0;
  for (int i=0; i<= pr->nbBranches;i++){
    if (tab[i]!=-1){
      tab[i] = (i-shift);
    }
    else {
      shift++;
      if (i<pr->nbINodes) inodes_shift++;
    }
  }
  Pr* prReduced = new Pr(pr->nbINodes-inodes_shift,pr->nbBranches-shift);
  prReduced->copy(pr);
  
  Node** nodesReduced = new Node*[prReduced->nbBranches+1];
  nodesReduced[0]=new Node();
  nodesReduced[0]->P=-1;
  nodesReduced[0]->type=nodes[0]->type;
  nodesReduced[0]->lower=nodes[0]->lower;
  nodesReduced[0]->upper=nodes[0]->upper;
  nodesReduced[0]->D=nodes[0]->D;
  nodesReduced[0]->L=nodes[0]->L;
  for (int i=1; i<=pr->nbBranches; i++) {
    if (tab[i]!=-1) {
      nodesReduced[tab[i]]=new Node();
      nodesReduced[tab[i]]->P=tab[nodes[i]->P];
      nodesReduced[tab[i]]->B=nodes[i]->B;
      nodesReduced[tab[i]]->type=nodes[i]->type;
      nodesReduced[tab[i]]->status=nodes[i]->status;
      nodesReduced[tab[i]]->lower=nodes[i]->lower;
      nodesReduced[tab[i]]->upper=nodes[i]->upper;
      nodesReduced[tab[i]]->D=nodes[i]->D;
      nodesReduced[tab[i]]->L=nodes[i]->L;
    }
  }
  if (pr->ratePartition.size()>0) {
    for (int i=0;i<=pr->nbBranches;i++){
      if (tab[i]!=-1) {
        nodesReduced[tab[i]]->rateGroup = nodes[i]->rateGroup;
      }
    }
  }
  for (int i=0;i<pr->internalConstraints.size();i++){
    Date* d = pr->internalConstraints[i];
    if (tab[d->id] != -1){
      int m = d->mrca.size();
      if (m>0 && pr->estimate_root!="" && pr->estimate_root!="k"){
        vector<int> ignoredNodes;
        for (int j=0;j<d->mrca.size();j++){
          if (tab[d->mrca[j]]==-1){
            d->mrca.erase(d->mrca.begin()+j);
            ignoredNodes.push_back(d->mrca[j]);
          } else {
            d->mrca[j] = tab[d->mrca[j]];
          }
        }
        if (m>=2 && d->mrca.size()<2){
          ostringstream ss;
          ss<<"- The input date constraint of the node "<<d->label<<" was ignored due to outliers removal.\n";
          prReduced->warningMessage.push_back(ss.str());
        } else if (ignoredNodes.size()>0){
          ostringstream ss;
          ss<<"- The tips ";
          for (int j=0;j<ignoredNodes.size();j++){
            ss<<nodes[ignoredNodes[j]]->L<<" ";
          }
          ss<<"are outliers and were removed, that might effect the input date constraint of the node "<<d->label<<"\n";
          prReduced->warningMessage.push_back(ss.str());
          nodesReduced[tab[d->id]]->type = 'n';
          nodesReduced[tab[d->id]]->status = 0;
        } else {
          d->id = tab[d->id];
          prReduced->internalConstraints.push_back(d);
        }
      } else {
        d->id = tab[d->id];
        d->mrca.clear();
        prReduced->internalConstraints.push_back(d);
      }
    }
  }
  computeSuc_polytomy(prReduced, nodesReduced);
  computeVariance(prReduced,nodesReduced);
  nodes = nodesReduced;
  pr = prReduced;
  initConstraint(pr, nodes);
}

bool remove_outlier_nodes(Pr* &pr,Node** &nodes){
  int* tab = new int[pr->nbBranches+1];
  for (int i=0;i<=pr->nbBranches;i++) tab[i] = i;
  bool keepRoot = true;
  int i=0;
  //int shift = 0;
  while (i<pr->outlier.size()){
    //if (pr->outlier[i] >= pr->nbINodes){
    keepRoot = remove_one_tip(pr,nodes,pr->outlier[i],tab) && keepRoot;
    //} else {//ignored the input date of the node
    //    pr->internalConstraints.erase(pr->internalConstraints.begin()+pr->outlier[i] - shift);
    //    shift++;
    //}
    i++;
  }
  shift_node_id(pr,nodes,tab);
  delete[] tab;
  return keepRoot;
}

void set_outlier_unknown(Pr* &pr,Node** &nodes){
  for (int i=0;i<pr->outlier.size();i++){
    nodes[pr->outlier[i]]->type = 'n';
  }
  cout<<endl;
}

vector<int> sampleNoRepeat(vector<int> array,int ex, int size){
  swap(array[ex],array[array.size()-1]);
  vector<int> result;
  for (int i=0; i< size;i++){
    int a = std::rand() % (array.size()-1-i);
    result.push_back(array[a]);
    swap(array[a],array[array.size()-2-i]);
  }
  return result;
}

vector<double> residus_lsd(Pr* pr,Node** nodes){
  vector<double> res;
  for (int i=1;i<=pr->nbBranches;i++){
    double r = (nodes[i]->B - pr->rho*(nodes[i]->D - nodes[nodes[i]->P]->D))*(nodes[i]->B - pr->rho*(nodes[i]->D - nodes[nodes[i]->P]->D))/(nodes[i]->V);
    res.push_back(r);
  }
  return res;
}

vector<double> residus_rtt(Pr* pr,Node** nodes){////rewrite this function
  vector<double> res;
  for (int i=1;i<=pr->nbBranches;i++){
    double r = (nodes[i]->B - pr->rho*(nodes[i]->D - nodes[nodes[i]->P]->D))/sqrt(nodes[i]->V);
    res.push_back(r);
  }
  return res;
}

void calculateRoot2DatedNode(Pr* pr,Node** nodes,vector<double> &paths){
  int count=0;
  for (int i=0;i<=pr->nbBranches;i++){
    if (nodes[i]->type == 'p' || nodes[i]->type == 'b'){
      int k=i;
      double rtt = 0;
      while (k!=0){
        rtt += nodes[k]->B;
        k = nodes[k]->P;
      }
      paths.push_back(rtt);
      count++;
    }
  }
}

void calculateRoot2DatedNode(Pr* pr,Node** nodes,vector<double> &paths,vector<double> &dates){
  for (int i=pr->nbINodes;i<=pr->nbBranches;i++){
    if (nodes[i]->type == 'p'){
      int k=i;
      double rtt = 0;
      while (k!=0){
        rtt += nodes[k]->B;
        k = nodes[k]->P;
      }
      paths.push_back(rtt);
    }
  }
  vector<int> visited;
  for (int i=0;i<pr->internalConstraints.size();i++){
    Date* no = pr->internalConstraints[i];
    if ((no->type=='p') && !isIn(no->id,visited)){
      int k=no->id;
      double rtt = 0;
      while (k!=0){
        rtt += nodes[k]->B;
        k = nodes[k]->P;
      }
      paths.push_back(rtt);
      dates.push_back(nodes[no->id]->D);
      visited.push_back(no->id);
    }
  }
}

void calculateRoot2DatedNode(Pr* pr,Node** nodes,vector<double> &paths,vector<double> &dates_min,vector<double> &dates_max){
  for (int i=pr->nbINodes;i<=pr->nbBranches;i++){
    if (nodes[i]->type == 'p' || nodes[i]->type == 'b'){
      int k=i;
      double rtt = 0;
      while (k!=0){
        rtt += nodes[k]->B;
        k = nodes[k]->P;
      }
      paths.push_back(rtt);
    }
  }
  vector<int> visited;
  for (int i=0;i<pr->internalConstraints.size();i++){
    Date* no = pr->internalConstraints[i];
    if ((no->type=='p' || no->type=='b') && !isIn(no->id,visited)){
      int k=no->id;
      double rtt = 0;
      while (k!=0){
        rtt += nodes[k]->B;
        k = nodes[k]->P;
      }
      paths.push_back(rtt);
      if (no->type == 'p'){
        dates_min.push_back(nodes[no->id]->D);
        dates_max.push_back(nodes[no->id]->D);
      } else {
        dates_min.push_back(nodes[no->id]->lower);
        dates_max.push_back(nodes[no->id]->upper);
      }
      visited.push_back(no->id);
    }
  }
}

bool median_rate(Pr* pr,Node** nodes, vector<double> dates, vector<int>* samples,bool addInternalDates,vector<int>& tab,vector<double> &residus_min,vector<double> &residus_max){
  double rate;
  if (pr->givenRate[0]){
    rate = pr->rho;
  }
  else{
    vector<double> paths;
    if (addInternalDates) calculateRoot2DatedNode(pr,nodes,paths,dates);
    else calculateRoot2DatedNode(pr,nodes,paths);
    vector<double> rates;
    /////re order dates & paths so that dates increasing
    reorder(dates,paths,tab);
    double mean_date=0;
    double mean_path=0;
    for (int i = 0; i< paths.size();i++){
      mean_date += dates[i];
      mean_path += paths[i];
      vector<double> slopes;
      for (vector<int>::iterator iter = samples[i].begin(); iter != samples[i].end(); iter++){
        if ((*iter < paths.size()) && dates[*iter] != dates[i]){
          double slope = (paths[*iter] - paths[i])/(dates[*iter] - dates[i]);
          slopes.push_back(slope);
        }
      }
      if (!slopes.empty()){
        double m = median(slopes);
        if (m>0) rates.push_back(m);
      }
    }
    mean_date /= paths.size();
    mean_path /= paths.size();
    if (rates.size()==0) return false;
    else {
      rate = median(rates);
      cout<<"Robust regression rate: "<<rate<<endl;
      double intercept = mean_path - rate*mean_date;
      // Signed weighted residuals: (y - yhat) / sqrt(max(yhat, 0) + b)
      for (int i=0;i<paths.size();i++){
        if (nodes[tab[i]]->type=='p'){
          double yhat = rate*dates[i]+intercept;
          residus_min[i] = (paths[i]-yhat)/sqrt(max(yhat,0.)+pr->b);
          residus_max[i] = residus_min[i];
        } else if (nodes[tab[i]]->type=='b'){
          double date_min = nodes[tab[i]]->lower;
          double date_max = nodes[tab[i]]->upper;
          double yhat_min = rate*date_min+intercept;
          double yhat_max = rate*date_max+intercept;
          residus_min[i] = (paths[i]-yhat_min)/sqrt(max(yhat_min,0.)+pr->b);
          residus_max[i] = (paths[i]-yhat_max)/sqrt(max(yhat_max,0.)+pr->b);
        }
      }
    }
  }
  return true;
}

vector<int> outliers_rooted(Pr* pr,Node** nodes,vector<int>* samples, vector<double> dates,vector<int>& tab, bool addInternalDates, bool both,bool& consistent){
  cout<<"Calculating the outlier nodes with Tukey fence k="<<pr->e<<" (setable via option -e)..."<<endl;
  vector<double> residus_min(dates.size());
  vector<double> residus_max(dates.size());
  consistent = median_rate(pr,nodes,dates, samples,addInternalDates,tab, residus_min, residus_max);
  vector<int> outliers;
  // Double Tukey fence (< Q1 - k*IQR or > Q3 + k*IQR) on signed weighted residuals
  double Q1_min,Q3_min;
  quantile(residus_min,Q1_min,Q3_min);
  double low_min = Q1_min - pr->e*(Q3_min-Q1_min);
  double high_min = Q3_min + pr->e*(Q3_min-Q1_min);
  double Q1_max=0,Q3_max=0,low_max=0,high_max=0;
  if (both){
    quantile(residus_max,Q1_max,Q3_max);
    low_max = Q1_max - pr->e*(Q3_max-Q1_max);
    high_max = Q3_max + pr->e*(Q3_max-Q1_max);
  }
  for (int i=0;i<dates.size();i++) {
    // Bounded dates ('b') are flagged only if both endpoints fall outside the same side
    bool is_low = (residus_min[i] < low_min) && (!both || residus_max[i] < low_max);
    bool is_high = (residus_min[i] > high_min) && (!both || residus_max[i] > high_max);
    if (is_low || is_high){
        outliers.push_back(tab[i]);
    }
  }
  return outliers;
}



