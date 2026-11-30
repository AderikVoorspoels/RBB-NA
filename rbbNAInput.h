/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Input parsing shared by RBBNA and RBBNANODER.

   Two input syntaxes are supported:

   - residue based (preferred), which needs a MOLINFO structure:
       PAIR=res1,res2                       a base pair
       STEP=res1,res2,res3,res4             a base pair step (same order as BASE1..BASE4)
       STRAND1=resA-resB STRAND2=resC-resD  a duplex, each strand given 5'->3'
     Residues follow the MOLINFO convention: 5, A5 or A_5 (chain A, residue 5).
     Atoms are looked up by name and base types are read from residue names.
     Without FITTED, the three frame atoms (C1', N9/N1, C4/C2) are looked up by
     name; BASEATOMSn=res,name1,name2,name3 overrides them for one base, e.g.
     for a modified base with non-standard atom names. The three atoms must be
     bonded in a chain in the MOLINFO structure: this catches modified bases
     where the names do not give the frame (pseudouridine is bonded through C5).

   - legacy, kept for compatibility:
       BASE1..BASE4 (+TYPE1..TYPE4), or ENDS + SEQUENCE (+RNA)
     Atoms are found by fixed offsets from the C1' atom, which assumes the
     AMBER/GROMACS atom order within each residue. When a MOLINFO is present
     the picked atoms are checked against their expected names.

   Both syntaxes produce the same thing: the type of every base, the atoms of
   every base in the order expected by the fit (C1', then the ring atoms), and
   the mode (pair, step or sequence). In sequence mode the bases alternate
   between strand I and its partner on strand II.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#ifndef __RBBNA_INPUT_H
#define __RBBNA_INPUT_H

#include "core/ActionAtomistic.h"
#include "core/ActionSet.h"
#include "core/Atoms.h"
#include "core/GenericMolInfo.h"
#include "core/PlumedMain.h"
#include "tools/AtomNumber.h"
#include "tools/Tools.h"

#include <cstdio>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace PLMD {
namespace colvar {
namespace rbbnainput {

enum class Mode {pair=0, step=1, sequence=2};

struct BaseSpec {
  char type;                       // A, C, G, T, U, or 'X' when unknown (only allowed without FITTED)
  std::vector<AtomNumber> atoms;   // the frame atoms first: C1', N9/N1, C4/C2, then the remaining ring atoms when fitting
  std::string label;               // used for logging
};

struct ParsedInput {
  Mode mode;
  std::vector<BaseSpec> bases;
  bool legacy;
};

// remove leading and trailing blanks (Tools::stripLeadingAndTrailingBlanks keeps trailing blanks when there are leading ones)
inline std::string trimmed(const std::string& s) {
  std::size_t first=s.find_first_not_of(" \t");
  if(first==std::string::npos) return "";
  return s.substr(first, s.find_last_not_of(" \t")-first+1);
}

inline bool isPurine(char type) { return type=='A' || type=='G'; }

// atom names of every base type, in the order of the model coordinates in fit()
inline const std::vector<std::string>& fitAtomNames(char type) {
  static const std::vector<std::string> purine = {"C1'","N9","C4","C8","N1","C2","N3","C5","C6","N7"};
  static const std::vector<std::string> pyrimidine = {"C1'","N1","C2","C6","N3","C4","C5"};
  return isPurine(type) ? purine : pyrimidine;
}

// base type from a residue name: DA, DA5, DA3, DAN, A, A5, A3, AN, RA, RA5, ... and ADE/CYT/GUA/THY/URA.
// Anything else (for example a modified base) returns 'X'.
inline char baseTypeFromResname(std::string name) {
  name=trimmed(name);  // pdb residue names are padded
  if(name=="ADE") return 'A';
  if(name=="CYT") return 'C';
  if(name=="GUA") return 'G';
  if(name=="THY") return 'T';
  if(name=="URA") return 'U';
  if(name.size()>1 && (name[0]=='D' || name[0]=='R')) name=name.substr(1);
  if(name.size()==2 && (name[1]=='5' || name[1]=='3' || name[1]=='N')) name=name.substr(0,1);
  if(name.size()==1 && std::string("ACGTU").find(name[0])!=std::string::npos) return name[0];
  return 'X';
}

inline char complementOf(char type, bool rna) {
  switch(type) {
  case 'A': return rna ? 'U' : 'T';
  case 'C': return 'G';
  case 'G': return 'C';
  case 'T': return 'A';
  case 'U': return 'A';
  }
  return 'X';
}

// a residue as given in the input: chain ("*" when not given) and residue number
struct ResidueId {
  std::string chain;
  int number;
  std::string text;
};

inline ResidueId parseResidue(const Action& action, const std::string& text) {
  ResidueId r; r.text=text;
  std::size_t underscore=text.find('_');
  std::string num;
  if(underscore!=std::string::npos) {
    r.chain=text.substr(0,underscore);
    num=text.substr(underscore+1);
  } else {
    std::size_t firstdigit=text.find_first_of("0123456789");
    if(firstdigit==std::string::npos) action.error("cannot read residue '"+text+"': expected for example 5, A5 or A_5");
    r.chain = firstdigit==0 ? "*" : text.substr(0,firstdigit);
    num=text.substr(firstdigit);
  }
  if(num.empty() || num.find_first_not_of("0123456789")!=std::string::npos || !Tools::convertNoexcept(num,r.number))
    action.error("cannot read residue '"+text+"': expected for example 5, A5 or A_5");
  if(r.chain.empty()) action.error("cannot read residue '"+text+"': empty chain identifier");
  return r;
}

// expand a strand given as a list of residues and/or ranges first-last (within one chain)
inline std::vector<ResidueId> expandStrand(const Action& action, const std::vector<std::string>& items) {
  std::vector<ResidueId> out;
  for(const auto& item : items) {
    // a range has a dash that is not the first character
    std::size_t dash=item.find('-',1);
    if(dash==std::string::npos) { out.push_back(parseResidue(action,item)); continue; }
    ResidueId first=parseResidue(action,item.substr(0,dash));
    ResidueId last=parseResidue(action,item.substr(dash+1));
    if(last.chain=="*") last.chain=first.chain;
    if(first.chain!=last.chain) action.error("residue range '"+item+"' must stay within one chain");
    int stride = (last.number>=first.number) ? 1 : -1;
    for(int n=first.number; n!=last.number+stride; n+=stride) {
      ResidueId r; r.chain=first.chain; r.number=n;
      r.text = (first.chain=="*") ? std::to_string(n) : first.chain+"_"+std::to_string(n);
      out.push_back(r);
    }
  }
  return out;
}

// atom lookup by (chain, residue number, atom name) built once from the MOLINFO structure
class NameIndex {
  struct Residue { std::string name; std::map<std::string,AtomNumber> atoms; };
  std::map<std::pair<std::string,int>,Residue> residues;
public:
  explicit NameIndex(const GenericMolInfo& moldat) {
    unsigned found=0, size=moldat.getPDBsize();
    // atom numbers come from the pdb serials, which may have gaps; scan until all atoms are found
    for(unsigned i=0; found<size && i<100u*size+1000000u; i++) {
      AtomNumber a=AtomNumber::index(i);
      if(!moldat.checkForAtom(a)) continue;
      found++;
      Residue& res=residues[std::make_pair(moldat.getChainID(a),(int)moldat.getResidueNumber(a))];
      res.name=trimmed(moldat.getResidueName(a));
      res.atoms.emplace(trimmed(moldat.getAtomName(a)),a);
    }
  }
  const Residue* find(const Action& action, const ResidueId& r, std::string* chain=nullptr) const {
    const Residue* hit=nullptr; std::string hitchain;
    for(const auto& entry : residues) {
      if(entry.first.second!=r.number) continue;
      if(r.chain!="*" && entry.first.first!=r.chain) continue;
      if(hit) action.error("residue "+r.text+" is found in chains "+hitchain+" and "+entry.first.first+": please give the chain, e.g. "+hitchain+r.text);
      hit=&entry.second; hitchain=entry.first.first;
    }
    if(!hit) action.error("residue "+r.text+" not found in the MOLINFO structure");
    if(chain) *chain=hitchain;
    return hit;
  }
  std::string residueName(const Action& action, const ResidueId& r) const { return find(action,r)->name; }
  bool hasAtom(const Action& action, const ResidueId& r, const std::string& name) const {
    const Residue* res=find(action,r);
    if(res->atoms.count(name)) return true;
    return name=="C1'" && res->atoms.count("C1*");  // old pdb naming
  }
  AtomNumber atom(const Action& action, const ResidueId& r, const std::string& name) const {
    const Residue* res=find(action,r);
    auto it=res->atoms.find(name);
    if(it==res->atoms.end() && name=="C1'") it=res->atoms.find("C1*");
    if(it==res->atoms.end()) action.error("atom "+name+" not found in residue "+r.text+" ("+res->name+")");
    return it->second;
  }
  // the expected name of an atom, or "" when the atom is not in the structure
  static std::string nameOf(const GenericMolInfo& moldat, AtomNumber a) {
    return moldat.checkForAtom(a) ? moldat.getAtomName(a) : std::string();
  }
};

inline GenericMolInfo* findMolInfo(ActionAtomistic& action) {
  return action.plumed.getActionSet().selectLatest<GenericMolInfo*>(&action);
}

////////////////////////////////////////////////////////////////////////////////////////////////
// legacy input: atoms by fixed offsets from C1' (AMBER/GROMACS atom order)

inline void legacyCompleteBase(char type, AtomNumber c1, std::vector<AtomNumber>& atoms, AtomNumber& next) {
  int start=c1.index();
  std::vector<int> offsets; int length=0;
  switch(type) {
  case 'A': offsets={0,2,15,3,11,12,14,6,7,5}; length=32; break;   // C1' N9 C4 C8 N1 C2 N3 C5 C6 N7
  case 'C': offsets={0,2,12,3,11,7,5};         length=30; break;   // C1' N1 C2 C6 N3 C4 C5
  case 'G': offsets={0,2,16,3,9,11,15,6,7,5};  length=33; break;   // C1' N9 C4 C8 N1 C2 N3 C5 C6 N7
  case 'T': offsets={0,2,14,3,12,10,5};        length=32; break;   // C1' N1 C2 C6 N3 C4 C5
  case 'U': offsets={0,2,11,3,9,7,5};          length=29; break;   // C1' N1 C2 C6 N3 C4 C5
  }
  atoms.clear();
  for(int o : offsets) atoms.push_back(AtomNumber::index(start+o));
  next=AtomNumber::index(start+length);
}

inline char legacyType(const Action& action, const std::string& key, const std::string& text) {
  if(text.size()!=1 || std::string("ACGTU").find(text[0])==std::string::npos)
    action.error(key+"="+text+" is not a base type: use A, C, G, T or U");
  return text[0];
}

inline ParsedInput parseLegacy(ActionAtomistic& action, bool fitted, bool rna,
                               const std::vector<std::vector<AtomNumber>>& baseKeys, const std::vector<AtomNumber>& ends) {
  ParsedInput in; in.legacy=true;
  if(ends.empty()) {
    if(baseKeys[0].empty() || baseKeys[1].empty()) action.error("please specify BASE1 and BASE2 (or PAIR) if not using sequence mode");
    bool step = !baseKeys[2].empty() || !baseKeys[3].empty();
    if(step && (baseKeys[2].empty() || baseKeys[3].empty())) action.error("please specify both BASE3 and BASE4 if using step mode");
    in.mode = step ? Mode::step : Mode::pair;
    unsigned nb = step ? 4 : 2;
    for(unsigned b=0; b<nb; b++) {
      BaseSpec base; base.label="base"+std::to_string(b+1);
      if(fitted) {
        if(baseKeys[b].size()!=1) action.error("number of atoms in BASE"+std::to_string(b+1)+" should be 1 (the C1' atom) when using FITTED");
        std::string typeIn; action.parse("TYPE"+std::to_string(b+1),typeIn);
        if(typeIn.empty()) action.error("TYPE"+std::to_string(b+1)+" is needed with FITTED");
        base.type=legacyType(action,"TYPE"+std::to_string(b+1),typeIn);
        AtomNumber next; legacyCompleteBase(base.type,baseKeys[b][0],base.atoms,next);
      } else {
        if(baseKeys[b].size()!=3) action.error("number of atoms in BASE"+std::to_string(b+1)+" should be 3 (C1', N1/N9, C2/C4) without FITTED");
        std::string typeIn; action.parse("TYPE"+std::to_string(b+1),typeIn);   // not needed, accepted for compatibility
        base.type = typeIn.empty() ? 'X' : legacyType(action,"TYPE"+std::to_string(b+1),typeIn);
        base.atoms=baseKeys[b];
      }
      in.bases.push_back(base);
    }
    return in;
  }

  if(!(baseKeys[0].empty() && baseKeys[1].empty() && baseKeys[2].empty() && baseKeys[3].empty()))
    action.error("BASEn and ENDS keywords are incompatible");
  if(ends.size()!=4) action.error("please specify the four ends of the double stranded nucleic acid");
  in.mode=Mode::sequence;
  std::string seq; action.parse("SEQUENCE",seq);
  if(seq.empty()) action.error("SEQUENCE is needed with ENDS");
  unsigned length=seq.size();
  std::vector<char> types53(length), types35(length);
  for(unsigned j=0; j<length; j++) {
    types53[j]=legacyType(action,"SEQUENCE letter",std::string(1,seq[j]));
    types35[j]=complementOf(types53[j],rna);
  }
  std::vector<std::vector<AtomNumber>> atoms53(length), atoms35(length);
  AtomNumber current53=ends[0], current35=ends[2], next;
  for(unsigned j=0; j<length; j++) {
    legacyCompleteBase(types53[j],current53,atoms53[j],next);
    if(rna) next=AtomNumber::index(next.index()+1);
    current53=next;
    // the complementary strand is walked from its own 5' end, i.e. from the partner of the last base
    legacyCompleteBase(types35[length-j-1],current35,atoms35[length-j-1],next);
    if(rna) next=AtomNumber::index(next.index()+1);
    current35=next;
  }
  for(unsigned j=0; j<length; j++) {
    BaseSpec b1; b1.type=types53[j]; b1.atoms=atoms53[j]; b1.label="strand I base "+std::to_string(j+1);
    BaseSpec b2; b2.type=types35[j]; b2.atoms=atoms35[j]; b2.label="strand II partner of base "+std::to_string(j+1);
    in.bases.push_back(b1); in.bases.push_back(b2);
  }
  return in;
}

// compare atoms picked by offset with the names they should have; warn on any mismatch
inline void legacyCrossCheck(ActionAtomistic& action, const ParsedInput& in) {
  GenericMolInfo* moldat=findMolInfo(action);
  if(!moldat) {
    action.log.printf("  legacy input without MOLINFO: atoms are found by offsets from C1' (AMBER/GROMACS atom order) and are not checked\n");
    return;
  }
  unsigned mismatches=0;
  for(const auto& base : in.bases) {
    if(base.type=='X') continue;
    const auto& names=fitAtomNames(base.type);
    for(unsigned n=0; n<base.atoms.size() && n<names.size(); n++) {
      std::string got=trimmed(NameIndex::nameOf(*moldat,base.atoms[n]));
      std::string want=names[n];
      if(got==want || (want=="C1'" && got=="C1*")) continue;
      mismatches++;
      if(mismatches<=10) action.log.printf("  WARNING: %s: atom %d is %s in the MOLINFO structure, expected %s\n",
                                             base.label.c_str(), base.atoms[n].serial(), got.empty() ? "missing" : got.c_str(), want.c_str());
    }
  }
  if(mismatches) action.warning(std::to_string(mismatches)+" atoms picked by the legacy input do not have the expected names. "
                                  "The legacy input assumes the AMBER/GROMACS atom order; use PAIR/STEP/STRAND1/STRAND2 to select atoms by name");
  else action.log.printf("  legacy input: all atoms checked against the MOLINFO names\n");
}

////////////////////////////////////////////////////////////////////////////////////////////////
// residue input: atoms by name through MOLINFO

// Without FITTED, the frame is only right if the second atom is the glycosidic atom (bonded to C1')
// and the third atom is a ring atom bonded to it. Names alone cannot guarantee this for modified bases:
// pseudouridine, for example, has an N1 that is not bonded to C1' (its glycosidic atom is C5).
// Check the bonds on the MOLINFO reference structure.
inline bool looksBonded(double distanceNm) { return distanceNm>0.12 && distanceNm<0.18; }

inline void checkFrameBonds(Action& action, const GenericMolInfo& moldat, double lengthToNm, const BaseSpec& base,
                            const std::vector<std::string>& names, bool userGiven) {
  double d12=lengthToNm*delta(moldat.getPosition(base.atoms[0]),moldat.getPosition(base.atoms[1])).modulo();
  double d23=lengthToNm*delta(moldat.getPosition(base.atoms[1]),moldat.getPosition(base.atoms[2])).modulo();
  if(looksBonded(d12) && looksBonded(d23)) return;
  char buf[200];
  std::snprintf(buf,sizeof(buf),"%s-%s is %.2f A and %s-%s is %.2f A in the MOLINFO structure, expected bonds (1.2-1.8 A)",
                names[0].c_str(),names[1].c_str(),10*d12,names[1].c_str(),names[2].c_str(),10*d23);
  std::string msg=base.label+": frame atoms "+names[0]+","+names[1]+","+names[2]+" are not bonded in a chain: "+buf+". "
                  "The frame needs C1', the glycosidic atom bonded to it, and the ring atom next to that (the equivalent of C4 in purines, C2 in pyrimidines)";
  if(userGiven) action.warning(msg);
  else action.error(msg+". If this is a modified base (pseudouridine is bonded through C5), give its frame atoms with BASEATOMSn=residue,C1',atom2,atom3; "
                    "if the MOLINFO structure has no real coordinates, use one written from the simulation (e.g. gmx editconf -f topol.tpr -o reference.pdb)");
}

inline BaseSpec baseFromResidue(Action& action, const NameIndex& index, const GenericMolInfo& moldat, double lengthToNm,
                                const ResidueId& r, bool fitted, const std::map<std::string,std::vector<std::string>>& overrides) {
  BaseSpec base; base.label="residue "+r.text;
  std::string chain; const std::string resname=index.find(action,r,&chain)->name;
  base.label+=" ("+resname+")";
  base.type=baseTypeFromResname(resname);
  std::string key=chain+"_"+std::to_string(r.number);
  auto over=overrides.find(key);
  if(fitted) {
    if(over!=overrides.end()) action.error("BASEATOMS can only be used without FITTED (residue "+r.text+")");
    if(base.type=='X') action.error("residue "+r.text+" ("+resname+") is not a standard nucleotide, so it cannot be fitted: "
                                      "use the input without FITTED for modified bases");
    for(const auto& name : fitAtomNames(base.type)) base.atoms.push_back(index.atom(action,r,name));
    return base;
  }
  std::vector<std::string> names;
  bool userGiven = over!=overrides.end();
  if(userGiven) names=over->second;
  else {
    bool purine = (base.type!='X') ? isPurine(base.type) : index.hasAtom(action,r,"N9");
    names = purine ? std::vector<std::string>{"C1'","N9","C4"} : std::vector<std::string>{"C1'","N1","C2"};
  }
  for(const auto& name : names) base.atoms.push_back(index.atom(action,r,name));
  checkFrameBonds(action,moldat,lengthToNm,base,names,userGiven);
  return base;
}

inline ParsedInput parseResidues(ActionAtomistic& action, bool fitted,
                                 const std::vector<std::string>& pair, const std::vector<std::string>& step,
                                 const std::vector<std::string>& strand1, const std::vector<std::string>& strand2) {
  ParsedInput in; in.legacy=false;
  int given = !pair.empty() + !step.empty() + (!strand1.empty() || !strand2.empty());
  if(given>1) action.error("PAIR, STEP and STRAND1/STRAND2 are incompatible: use one of them");
  GenericMolInfo* moldat=findMolInfo(action);
  if(!moldat) action.error("PAIR, STEP and STRAND1/STRAND2 need a MOLINFO action before this one");
  NameIndex index(*moldat);
  double lengthToNm=action.plumed.getAtoms().getUnits().getLength();  // MOLINFO positions are in MD length units

  // per-base atom name overrides: BASEATOMSn=residue,name1,name2,name3
  std::map<std::string,std::vector<std::string>> overrides;
  for(int i=1;; i++) {
    std::vector<std::string> words;
    if(!action.parseNumberedVector("BASEATOMS",i,words)) break;
    if(words.size()!=4) action.error("BASEATOMS"+std::to_string(i)+" should be a residue followed by three atom names (C1', N9/N1, C4/C2 equivalents)");
    ResidueId r=parseResidue(action,words[0]);
    std::string chain; index.find(action,r,&chain);
    overrides[chain+"_"+std::to_string(r.number)]={words[1],words[2],words[3]};
  }

  std::vector<ResidueId> residues;
  if(!pair.empty()) {
    in.mode=Mode::pair;
    if(pair.size()!=2) action.error("PAIR needs two residues: the base on strand I and its partner");
    for(const auto& p : pair) residues.push_back(parseResidue(action,p));
  } else if(!step.empty()) {
    in.mode=Mode::step;
    if(step.size()!=4) action.error("STEP needs four residues: base 1, its partner, base 2 (next on the strand of base 1), its partner");
    for(const auto& s : step) residues.push_back(parseResidue(action,s));
  } else {
    in.mode=Mode::sequence;
    if(strand1.empty() || strand2.empty()) action.error("please give both STRAND1 and STRAND2");
    std::vector<ResidueId> s1=expandStrand(action,strand1), s2=expandStrand(action,strand2);
    if(s1.size()!=s2.size()) action.error("STRAND1 has "+std::to_string(s1.size())+" residues but STRAND2 has "+std::to_string(s2.size()));
    if(s1.size()<2) action.error("STRAND1 and STRAND2 need at least two residues");
    // both strands are given 5'->3', so base i of strand I pairs with base N-1-i of strand II
    for(unsigned j=0; j<s1.size(); j++) { residues.push_back(s1[j]); residues.push_back(s2[s2.size()-1-j]); }
  }
  for(const auto& r : residues) in.bases.push_back(baseFromResidue(action,index,*moldat,lengthToNm,r,fitted,overrides));
  return in;
}

////////////////////////////////////////////////////////////////////////////////////////////////

inline void registerInputKeywords(Keywords& keys) {
  keys.add("optional","PAIR","residues of a base pair (needs MOLINFO): the base on strand I and its partner, e.g. PAIR=A5,B20");
  keys.add("optional","STEP","residues of a base pair step (needs MOLINFO): base 1, its partner, base 2 (next on the strand of base 1), its partner");
  keys.add("optional","STRAND1","residues of strand I in 5'->3' order (needs MOLINFO), as a list and/or range, e.g. STRAND1=A1-A12");
  keys.add("optional","STRAND2","residues of strand II in 5'->3' order (needs MOLINFO), e.g. STRAND2=B13-B24; STRAND1 base i pairs with STRAND2 base N+1-i");
  keys.add("numbered","BASEATOMS","without FITTED: a residue and the names of its three frame atoms (C1', N9/N1, C4/C2 equivalents), e.g. BASEATOMS1=A5,C1',N9,C8");
  keys.addFlag("RNA",false,"legacy input only: complete A in SEQUENCE with U instead of T");
  keys.add("atoms","BASE1","legacy (see PAIR/STEP): the C1' atom of the first base with FITTED, or its C1', N1/N9, C2/C4 atoms without");
  keys.add("optional","TYPE1","legacy: the type of the first base (A, C, G, T or U)");
  keys.add("atoms","BASE2","legacy (see PAIR/STEP): as BASE1, for the partner of the first base");
  keys.add("optional","TYPE2","legacy: the type of the second base (A, C, G, T or U)");
  keys.add("atoms","BASE3","legacy (see STEP): as BASE1, for the next base on the strand of the first base");
  keys.add("optional","TYPE3","legacy: the type of the third base (A, C, G, T or U)");
  keys.add("atoms","BASE4","legacy (see STEP): as BASE1, for the partner of the third base");
  keys.add("optional","TYPE4","legacy: the type of the fourth base (A, C, G, T or U)");
  keys.add("atoms","ENDS","legacy (see STRAND1/STRAND2): C1' atoms at the ends of the duplex: strand I 5' and 3', then strand II 5' and 3' (only the 5' ends are used)");
  keys.add("optional","SEQUENCE","legacy: the sequence of strand I (5'->3')");
}

// parse the whole input of the action and log what was selected
inline ParsedInput parseInput(ActionAtomistic& action, bool fitted) {
  bool rna=false; action.parseFlag("RNA",rna);
  std::vector<std::string> pair, step, strand1, strand2;
  action.parseVector("PAIR",pair);
  action.parseVector("STEP",step);
  action.parseVector("STRAND1",strand1);
  action.parseVector("STRAND2",strand2);
  std::vector<std::vector<AtomNumber>> baseKeys(4);
  for(unsigned b=0; b<4; b++) action.parseAtomList("BASE"+std::to_string(b+1),baseKeys[b]);
  std::vector<AtomNumber> ends; action.parseAtomList("ENDS",ends);

  bool residueInput = !pair.empty() || !step.empty() || !strand1.empty() || !strand2.empty();
  bool legacyInput = !ends.empty() || !baseKeys[0].empty() || !baseKeys[1].empty() || !baseKeys[2].empty() || !baseKeys[3].empty();
  if(residueInput && legacyInput) action.error("PAIR/STEP/STRAND1/STRAND2 cannot be combined with the legacy BASEn/ENDS keywords");
  if(!residueInput && !legacyInput) action.error("no bases given: use PAIR, STEP or STRAND1/STRAND2 (with MOLINFO), or the legacy BASEn/ENDS keywords");

  ParsedInput in;
  if(residueInput) {
    if(rna) action.log.printf("  RNA flag ignored: base types are read from the residue names\n");
    in=parseResidues(action,fitted,pair,step,strand1,strand2);
  } else {
    in=parseLegacy(action,fitted,rna,baseKeys,ends);
  }

  const char* modeName[]={"base pair","base pair step","sequence"};
  action.log.printf("  %s input, %s mode, %u bases\n", in.legacy ? "legacy" : "residue", modeName[(int)in.mode], (unsigned)in.bases.size());
  for(const auto& base : in.bases) {
    action.log.printf("    %s type %c atoms", base.label.c_str(), base.type);
    for(const auto& a : base.atoms) action.log.printf(" %d", a.serial());
    action.log.printf("\n");
  }
  if(in.legacy) legacyCrossCheck(action,in);
  return in;
}

}
}
}

#endif
