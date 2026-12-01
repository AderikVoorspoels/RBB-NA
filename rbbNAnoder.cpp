/* +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   Copyright (c) 2011-2020 The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ */
#include "colvar/Colvar.h"
#include "core/ActionRegister.h"
#include "rbbNAInput.h"
#include "tools/Pbc.h"
#include "tools/Vector.h"
#include "tools/Keywords.h"

#include <string>
#include <cmath>
//#include <unordered_map>
#include <vector>

using namespace std;

namespace PLMD {
namespace colvar {

// unit conversion for the model base coordinates used in fit(), which are given in Angstrom
static const double ANGSTROMTONM = 0.1;

// Sign convention for the intra-base-pair parameters (buckle, propeller, opening,
// shear, stretch, stagger). Internally the pair transformation is computed from the
// strand-I base to the strand-II base, which is the reverse of Curves+/3DNA (Tsukuba).
// Reversing it negates the rotation vector and translation while leaving the pair
// mid-frame (and hence all step parameters) unchanged, so multiplying the six
// intra-pair components and their derivatives by -1 yields the Curves+ convention.
static const double INTRAPAIRSIGN = -1.0;

//+PLUMEDOC rbbNAnoder
/*
This CV will calculate the rigid base coordinates of a DNA or RNA strand.
they come in 12N-6 components with N the number of base pairs analysed.
they are named here as in the literature:
(tilt, roll, twist, shift slide rise, buckle, proppeller, opening, shear, stretch, and stagger)
the first three are base pair step rotations, the folowing three base pair step translations, 
the next are the base pair rotations and the final three describe the base pair translations
this verion is for analysis alone and doesn't calculate derivatives

\par Examples

The bases are best selected by residue, which needs a MOLINFO structure with the atom order of the simulation.
Atoms are then found by name and base types are read from the residue names.
Residues are given as 5, A5 or A_5 (chain A, residue 5).

\plumedfile
MOLINFO STRUCTURE=reference.pdb
# a base pair: the base on strand I and its partner
bp: RBBNANODER PAIR=A5,B20 FITTED
# a base pair step: base 1, its partner, base 2 (next on the strand of base 1), its partner
st: RBBNANODER STEP=A5,B20,A6,B19 FITTED
# a duplex: both strands 5'->3'; base i of STRAND1 pairs with base N+1-i of STRAND2
dx: RBBNANODER STRAND1=A1-A12 STRAND2=B13-B24 FITTED
PRINT ARG=st.roll,st.tilt,st.twist STRIDE=100 FILE=COLVAR
\endplumedfile

Without FITTED the frame of every base is built from its C1', N9/N1 and C4/C2 atoms. These are found by name,
also for modified bases (a residue with an N9 atom is treated as a purine). BASEATOMSn=residue,name1,name2,name3
gives other atoms for one base. The three atoms must be bonded in a chain in the MOLINFO structure, which catches
bases whose atom names do not give the frame (pseudouridine is bonded through C5: use BASEATOMSn=residue,C1',C5,C4).

The legacy input selects atoms by serial number. With FITTED only the C1' atom of every base is given and the other
atoms are found by fixed offsets, which assumes the AMBER/GROMACS atom order:

\plumedfile
bp: RBBNANODER BASE1=72 BASE2=672 TYPE1=C TYPE2=G FITTED
dx: RBBNANODER ENDS=9,356,388,735 SEQUENCE=CGCGAATTCGCG FITTED
# without FITTED: C1', N1/N9, C2/C4 of every base, in this order
bp3: RBBNANODER BASE1=72,74,84 BASE2=672,674,688
\endplumedfile
(see also \ref MOLINFO and \ref PRINT)

*/
//+ENDPLUMEDOC

class rbbNAnoder : public Colvar {
  bool components;
  bool pbc;
  bool RNA;
  bool FITTED;
  enum mode {pair=0, step=1, sequence=2, empty=3};
  mode INPUTMODE;
  enum BaseType {A = 'A', C='C', G='G', T='T', U='U'};
  vector<char> BASES;
  vector<int> ATOMSINBASE;  // number of atoms requested for every base (frame atoms first)
  
public:
  explicit rbbNAnoder(const ActionOptions&);
// active methods:
  void calculate() override;
  static void registerKeywords(Keywords& keys);
//  static std::unordered_map<std::string,BaseType> const BaseTable;

private:
  
  void fit(char type, vector<VectorGeneric<3>> atoms, VectorGeneric<3> *fit1, VectorGeneric<3> *fit2, VectorGeneric<3> *fit3);
  double Determinant3x3(vector< VectorGeneric<3> > Matrix);
  VectorGeneric<3> EigenVals(vector<VectorGeneric<3>> Matrix);
  void EigenValsAndVectorsSymmetric(vector<VectorGeneric<3>> Matrix, VectorGeneric<3>* EigenValues, vector<VectorGeneric<3>>* EigenVectors);
  
  double Norm(VectorGeneric<3> vec);
  VectorGeneric<3> Normalize(VectorGeneric<3> vec);
  VectorGeneric<3> AxisRotation(VectorGeneric<3> v, VectorGeneric<3> k, double theta);

  vector<VectorGeneric<3>> RotationMatrix(vector<VectorGeneric<3>> frame1, vector<VectorGeneric<3>> frame2);
  VectorGeneric<3> RotationAxis(vector<VectorGeneric<3>> Q);
  double RotationAngle(vector<VectorGeneric<3>> Q);
  VectorGeneric<3> RotationVector(vector<VectorGeneric<3>> Q);

  vector<VectorGeneric<3>> midFrame(vector<VectorGeneric<3>> frame1, VectorGeneric<3> RotationVector);

  vector<VectorGeneric<3>> BaseFrame(VectorGeneric<3> glycosidic, VectorGeneric<3> internal);
  VectorGeneric<3> RefPoint(VectorGeneric<3> glycosidic, VectorGeneric<3> normal, VectorGeneric<3> nitrogen);
};

PLUMED_REGISTER_ACTION(rbbNAnoder,"RBBNANODER")

void rbbNAnoder::registerKeywords(Keywords& keys) {
  Colvar::registerKeywords( keys );
  keys.addFlag("FITTED",false,"fit the bases with an ideal base before calulation of relative deformation");
  rbbnainput::registerInputKeywords(keys);

  keys.addOutputComponent("tilt", "COMPONENTSSTEPROT", "the tilt component of the rotation");
  keys.addOutputComponent("roll", "COMPONENTSSTEPROT", "the roll component of the rotation");
  keys.addOutputComponent("twist", "COMPONENTSSTEPROT", "the twist component of the rotation");
  
  keys.addOutputComponent("shift", "COMPONENTSSTEPTRANS", "the tilt component of the rotation");
  keys.addOutputComponent("slide", "COMPONENTSSTEPTRANS", "the roll component of the rotation");
  keys.addOutputComponent("rise", "COMPONENTSSTEPTRANS", "the twist component of the rotation");
  
  keys.addOutputComponent("buckle", "COMPONENTSPAIRROT", "the tilt component of the rotation");
  keys.addOutputComponent("propeller", "COMPONENTSPAIRROT", "the roll component of the rotation");
  keys.addOutputComponent("opening", "COMPONENTSPAIRROT", "the twist component of the rotation");
  
  keys.addOutputComponent("shear", "COMPONENTSPAIRTRANS", "the tilt component of the rotation");
  keys.addOutputComponent("stretch", "COMPONENTSPAIRTRANS", "the roll component of the rotation");
  keys.addOutputComponent("stagger", "COMPONENTSPAIRTRANS", "the twist component of the rotation");
  
  for(int i=0; i<50; i++){
    keys.addOutputComponent("tilt"+to_string(i), "SEQCOMPONENTSSTEPROT"+to_string(i), "the tilt component of the rotation of step "+to_string(i));
    keys.addOutputComponent("roll"+to_string(i), "SEQCOMPONENTSSTEPROT"+to_string(i), "the roll component of the rotation of step "+to_string(i));
    keys.addOutputComponent("twist"+to_string(i), "SEQCOMPONENTSSTEPROT"+to_string(i), "the twist component of the rotation of step "+to_string(i));
    keys.addOutputComponent("shift"+to_string(i), "SEQCOMPONENTSSTEPTRANS"+to_string(i), "the tilt component of the rotation of step "+to_string(i));
    keys.addOutputComponent("slide"+to_string(i), "SEQCOMPONENTSSTEPTRANS"+to_string(i), "the roll component of the rotation of step "+to_string(i));
    keys.addOutputComponent("rise"+to_string(i), "SEQCOMPONENTSSTEPTRANS"+to_string(i), "the twist component of the rotation of step "+to_string(i));
  }

  for(int i=0; i<51; i++){
    keys.addOutputComponent("buckle"+to_string(i), "SEQCOMPONENTSPAIRROT"+to_string(i), "the tilt component of the rotation of pair "+to_string(i));
    keys.addOutputComponent("propeller"+to_string(i), "SEQCOMPONENTSPAIRROT"+to_string(i), "the roll component of the rotation of pair "+to_string(i));
    keys.addOutputComponent("opening"+to_string(i), "SEQCOMPONENTSPAIRROT"+to_string(i), "the twist component of the rotation of pair "+to_string(i));
    keys.addOutputComponent("shear"+to_string(i), "SEQCOMPONENTSPAIRTRANS"+to_string(i), "the tilt component of the rotation of pair "+to_string(i));
    keys.addOutputComponent("stretch"+to_string(i), "SEQCOMPONENTSPAIRTRANS"+to_string(i), "the roll component of the rotation of pair "+to_string(i));
    keys.addOutputComponent("stagger"+to_string(i), "SEQCOMPONENTSPAIRTRANS"+to_string(i), "the twist component of the rotation of pair "+to_string(i));
  }
  
}




rbbNAnoder::rbbNAnoder(const ActionOptions&ao):
  PLUMED_COLVAR_INIT(ao),
  pbc(true),
  components(true),
  RNA(false),
  FITTED(false)
{
  string dummy;

  bool nopbc=!pbc;
  parseFlag("NOPBC",nopbc);
  pbc=!nopbc;

  bool fitted;
  parseFlag("FITTED",fitted);
  parse("FITTED",dummy);
  FITTED = fitted;

  log.printf("  rbb-NA noder (no derivatives)\n");
  // read the bases (residue input through MOLINFO, or the legacy atom input), see rbbNAInput.h
  rbbnainput::ParsedInput input = rbbnainput::parseInput(*this, FITTED);
  parse("RNA",dummy);

  vector<AtomNumber> atoms;
  for(const auto& base : input.bases){
    BASES.push_back(base.type);
    ATOMSINBASE.push_back(base.atoms.size());
    atoms.insert(atoms.end(), base.atoms.begin(), base.atoms.end());
  }

  const vector<string> pairNames = {"buckle","propeller","opening","shear","stretch","stagger"};
  const vector<string> stepNames = {"tilt","roll","twist","shift","slide","rise"};
  switch(input.mode){
    case(rbbnainput::Mode::pair):{
      INPUTMODE = pair;
      for(const auto& name : pairNames){ addComponent(name); componentIsNotPeriodic(name); }
      break;
    }
    case(rbbnainput::Mode::step):{
      INPUTMODE = step;
      for(const auto& name : stepNames){ addComponent(name); componentIsNotPeriodic(name); }
      break;
    }
    case(rbbnainput::Mode::sequence):{
      INPUTMODE = sequence;
      int length = BASES.size()/2;
      for(int j=0; j<length; j++){  // same component order as before: pair j, then step j-1
        for(const auto& name : pairNames){ addComponent(name+to_string(j)); componentIsNotPeriodic(name+to_string(j)); }
        if(j>0){
          for(const auto& name : stepNames){ addComponent(name+to_string(j-1)); componentIsNotPeriodic(name+to_string(j-1)); }
        }
      }
      break;
    }
  }
  checkRead();

  // some log output
  if(pbc){ log.printf("  using periodic boundary conditions\n");
  }else{   log.printf("  without periodic boundary conditions\n");};

  if(FITTED){ log.printf("  using fitting to optimize parameters\n");
  }else{   log.printf("  without using fitting to optimize parameters\n");};

  log.printf("  %d Atoms will be used\n", (int)atoms.size());

  //get the atoms, then calculation can start
  requestAtoms(atoms);
}


//fitting
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

void rbbNAnoder::fit(char type, vector<VectorGeneric<3>> atoms, VectorGeneric<3> *fit1, VectorGeneric<3> *fit2, VectorGeneric<3> *fit3) {
  vector<VectorGeneric<3> > modelBaseCoords, T, eigenVectorsH, eigenVectorsK, Tt, TxTt, TtxT, R;
  VectorGeneric<3> eigenValues, eigenValuesDeSquared, fitAtom1, fitAtom2, fitAtom3;
  VectorGeneric<3> MC = Vector(0, 0, 0);
  int natoms, l, n, i, j;
  double DetT;

  T.resize(3);
  Tt.resize(3);
  TtxT.resize(3);
  TxTt.resize(3);
  R.resize(3);
  eigenVectorsH.resize(3);
  eigenVectorsK.resize(3);
  if(type == 'A' or type == 'G'){
    natoms = 10;
  }else{natoms = 7;}


  for (n = 0; n < natoms; n++) {
    MC += atoms[n];
  }
  MC = MC/natoms;
  for (n = 0; n < natoms; n++) {
    atoms[n] = atoms[n] - MC;
  }


     // define the model that the fit is to
  switch(type) {
    case ('A'): {
      modelBaseCoords = {Vector(1.57340, -2.41044, -0.12190), Vector(0.37786, -1.52945, -0.00531),
                        Vector(0.38110, -0.16006, -0.04011), Vector(-0.94428, -1.87750, 0.15888),
                        Vector(-0.11123, 2.43959, -0.04964), Vector(1.10298, 1.90641, -0.17768),
                        Vector(1.45731, 0.64079, -0.18694), Vector(-0.91754, 0.23706, 0.10110),
                        Vector(-1.16848, 1.61858, 0.09523), Vector(-1.75109, -0.86494, 0.22638)};
          // modelBaseNames = 
        break;
    }
    case('C'): {
      modelBaseCoords = {Vector(1.94866, -1.45161, -0.19029), Vector(0.74385, -0.58352, -0.07229),
                        Vector(0.93020, 0.79520, -0.12929), Vector(-0.49500, -1.12092, 0.08671),
                        Vector(-0.15547, 1.60399, -0.02329), Vector(-1.37969, 1.08626, 0.13371),
                        Vector(-1.59254, -0.32937, 0.19471)};
          // modelBaseNames =
      break;
    }
    case('G'): {
      modelBaseCoords = {Vector(1.58195, -2.39594, -0.12320), Vector(0.37714, -1.52785, -0.00520),
                        Vector(0.37551, -0.14975, -0.04020), Vector(-0.94239, -1.88689, 0.15880),
                        Vector(-0.10165, 2.41153, -0.05020), Vector(1.18367, 1.92662, -0.18720),
                        Vector(1.47916, 0.62851, -0.18920), Vector(-0.93480, 0.24071, 0.10280),
                        Vector(-1.25149, 1.62390, 0.10480), Vector(-1.76708, -0.87080, 0.22880)};
          // modelBaseNames =
      break;
    }
    case('T'): {
      modelBaseCoords = {Vector(1.95363, -1.45659, -0.19073), Vector(0.75787, -0.57587, -0.07419),
                        Vector(0.97215, 0.78019, -0.13405), Vector(-0.49400, -1.10811, 0.08633),
                        Vector(-0.15841, 1.56515, -0.02137), Vector(-1.45350, 1.11665, 0.14102),
                        Vector(-1.57773, -0.32139, 0.19302)};
          // modelBaseNames =
      break;
    }
    case('U'): {
      modelBaseCoords = {Vector(1.95363, -1.45659, -0.19073), Vector(0.75787, -0.57587, -0.07419),   
                        Vector(0.97215, 0.78019, -0.13405), Vector(-0.49400, -1.10811, 0.08633),
                        Vector(-0.15841, 1.56515, -0.02137), Vector(-1.45350, 1.11665, 0.14102),
                        Vector(-1.57773, -0.32139, 0.19302)};

      break;
    }
  }
  // Construct the Matrices T and Tt
  double weight = 1.00/((double)natoms);

  for(i=0; i<3; i++){
    for(j=0; j<3; j++){
      for(n=0; n<natoms; n++){
        T[i][j] += weight * atoms[n][j] * modelBaseCoords[n][i];
      }
      Tt[j][i] = T[i][j];
    }
  }

  DetT = Determinant3x3( T );

  // Construct the Matrices TxTt and TtxT
  for(i=0; i<3; i++){
    for(j=0; j<3; j++){
      TxTt[i][j] = T[0][i]*Tt[j][0] + T[1][i]*Tt[j][1] + T[2][i]*Tt[j][2];
      TtxT[i][j] = Tt[0][i]*T[j][0] + Tt[1][i]*T[j][1] + Tt[2][i]*T[j][2];
    }
  }

  // calculate the eigenVectors and Values
  EigenValsAndVectorsSymmetric(TxTt, &eigenValues, &eigenVectorsH);
  eigenValuesDeSquared = { sqrt(eigenValues[0]) ,sqrt(eigenValues[1]) ,sqrt(eigenValues[2]) };

  //EigenValsAndVectorsSymmetric(TtxT, &eigenValues, &eigenVectorsK);
  for ( i = 0; i < 2; i++) {
    for ( j = 0; j < 3; j++) {
      eigenVectorsK[i][j] = Tt[0][j]*eigenVectorsH[i][0] + Tt[2][j]*eigenVectorsH[i][2] + Tt[1][j]*eigenVectorsH[i][1];
      }
    eigenVectorsK[i] = eigenVectorsK[i]/eigenVectorsK[i].modulo();
  }
  // construct rotation Matrix

  if(DetT >= 0){
    eigenVectorsK[2] = crossProduct(eigenVectorsK[0], eigenVectorsK[1]);
    eigenVectorsK[2] = eigenVectorsK[2]/eigenVectorsK[2].modulo();
    for(i=0; i<3; i++){
      for(j=0; j<3; j++){
        R[i][j] = eigenVectorsK[0][i]*eigenVectorsH[0][j] + eigenVectorsK[1][i]*eigenVectorsH[1][j] + eigenVectorsK[2][i]*eigenVectorsH[2][j];
      }
    }
  }else{
    eigenVectorsK[2] = -1*crossProduct(eigenVectorsK[0], eigenVectorsK[1]);
    eigenVectorsK[2] = eigenVectorsK[2]/eigenVectorsK[2].modulo();
    for(i=0; i<3; i++){
      for(j=0; j<3; j++){
        R[i][j] = eigenVectorsK[0][i]*eigenVectorsH[0][j] + eigenVectorsK[1][i]*eigenVectorsH[1][j] - eigenVectorsK[2][i]*eigenVectorsH[2][j];
      }
    }
  }
  // Calculate best fit of the Three needed Atoms 
  for(i=0; i<3; i++){
    fitAtom1[i] = R[0][i]*modelBaseCoords[0][0] + R[1][i]*modelBaseCoords[0][1] + R[2][i]*modelBaseCoords[0][2]; // rotate the model N9 or N1 (=0) base to be as close as possible to the simulation atom
    fitAtom2[i] = R[0][i]*modelBaseCoords[1][0] + R[1][i]*modelBaseCoords[1][1] + R[2][i]*modelBaseCoords[1][2]; // rotate the model C*1 (=1) base to be as close as possible to the simulation atom
    fitAtom3[i] = R[0][i]*modelBaseCoords[2][0] + R[1][i]*modelBaseCoords[2][1] + R[2][i]*modelBaseCoords[2][2]; // rotate the model C4 or C2 (=2) base to be as close as possible to the simulation atom
  }

  // the model base coordinates are in Angstrom, positions in nm: convert the fitted offsets before placing them on the centroid
  *fit1=(ANGSTROMTONM*fitAtom1+MC);
  *fit2=(ANGSTROMTONM*fitAtom2+MC);
  *fit3=(ANGSTROMTONM*fitAtom3+MC);

  return;
}


double rbbNAnoder::Determinant3x3(vector< VectorGeneric<3> > Matrix){
  
  double D = Matrix[0][0]*Matrix[1][1]*Matrix[2][2] + Matrix[1][0]*Matrix[2][1]*Matrix[0][2] + Matrix[2][0]*Matrix[0][1]*Matrix[1][2];
  D -= Matrix[0][0]*Matrix[2][1]*Matrix[1][2] + Matrix[1][1]*Matrix[0][2]*Matrix[2][0] + Matrix[0][1]*Matrix[1][0]*Matrix[2][2];
  return D;
}


void rbbNAnoder::EigenValsAndVectorsSymmetric(vector<VectorGeneric<3>> Matrix, VectorGeneric<3>* EigenValues, vector<VectorGeneric<3>>* EigenVectors){
  VectorGeneric<3> eigVals;
  double temp, p1, q, p2, p, r, phi;
  int i, j, k;
  vector<VectorGeneric<3>> eye = {Vector(1, 0, 0), Vector(0, 1, 0), Vector(0, 0, 1)};
  p1 = Matrix[1][0]*Matrix[0][1] + Matrix[2][0]*Matrix[0][2] + Matrix[2][1]*Matrix[1][2];
  q = (Matrix[0][0]+Matrix[1][1]+Matrix[2][2])/3;               // trace(A) is the sum of all diagonal values
  p2 = (Matrix[0][0] - q)*(Matrix[0][0] - q) + (Matrix[1][1] - q)*(Matrix[1][1] - q) + (Matrix[2][2] - q)*(Matrix[2][2] - q) + 2*p1;
  p = sqrt(p2 / 6);
  vector<VectorGeneric<3>> B;
  B.resize(3);
  //B = (1 / p) * (A - q * I)    I is the identity matrix
  for(j=0; j<3; j++){
    for(i=0; i<3; i++){
      B[i][j] = (Matrix[i][j]-q*eye[i][j])/p;
    }
  }
    //B = (1 / p) * (A - q * I)    I is the identity matrix
  r = Determinant3x3( B ) / 2;

  if (r <= -1){
    phi = pi / 3;
  }else if(r >= 1){
    phi = 0;
  }else {
    phi = acos(r) / 3;
  }
  // the eigenvalues satisfy eig3 <= eig2 <= eig1

  eigVals[0] = p * 2 * cos(phi ) + q ;
  eigVals[2] = p * 2 * cos(phi + 2*pi/3 ) + q ;
  eigVals[1] = 3 * q - eigVals[0] - eigVals[2];

    //now eigenVectors
  VectorGeneric<3> EigenVector1, EigenVector2, EigenVector3, nonZeroColl, nonParrallelVec;
  VectorGeneric<3> checkVector;
  
  vector<VectorGeneric<3>> M = Matrix;

  for(i=0; i<3;  i++){
    M[i][i] -= eigVals[0]; // Matrix -I*lambda
  }

  for(i=0; i<3; i++){
    EigenVector1 = crossProduct(M[i%3], M[(i+1)%3]);
    if(EigenVector1.modulo()>=0.000001){ //two collumns were independent, and thus calculated eigen vector is in null space of M and eigen space of matrix
      EigenVector1 = EigenVector1/EigenVector1.modulo();
      break;
    }
  }

  if(EigenVector1.modulo()<0.000001) { //no two independent collumns
    if(!(eigVals[0]==eigVals[1]) ){
      eigVals[2] = eigVals[1];
      eigVals[1] = eigVals[0];
    }
    for (int i = 0; i < 3; ++i) {
      nonZeroColl = M[i];
      if(nonZeroColl.modulo()>=0.000001){
        if( (nonZeroColl[1]==0) && (nonZeroColl[2]==0) ) {
          nonParrallelVec = {0, 1, 0};
        }else{
          nonParrallelVec = {1, 0, 0};
        }  
        EigenVector1 = crossProduct(nonZeroColl, nonParrallelVec);
        EigenVector2 = crossProduct(EigenVector1, nonZeroColl);
        break;
      }
    }
    EigenVector3 = crossProduct(EigenVector1, EigenVector2);

    EigenVector1 = EigenVector1/EigenVector1.modulo();
    EigenVector2 = EigenVector2/EigenVector2.modulo();
    EigenVector3 = EigenVector3/EigenVector3.modulo();

    *EigenValues = eigVals;
    *EigenVectors = {EigenVector1, EigenVector2, EigenVector3};
    return;
  }


  M = Matrix;
  for(i=0; i<3;  i++){
    M[i][i] -= eigVals[1];
  }

  for(i=0; i<3; i++){
    EigenVector2 = crossProduct(M[i%3], M[(i+1)%3]);
    if(EigenVector2.modulo()>=0.0001){ //two collumns were independent, and thus calculated eigen vector is in null space of M and eigen space of matrix
      EigenVector2 = EigenVector2/EigenVector2.modulo();
      break;
    }
  }

  if(EigenVector2.modulo()<0.0001) { //no two independent collumns
    eigVals[2] = eigVals[1];
    for (int i = 0; i < 3; ++i) {
      nonZeroColl = M[i];
      if(nonZeroColl.modulo()>=0.0001){
        if( (nonZeroColl[1]==0) && (nonZeroColl[2]==0) ){
          nonParrallelVec = {0, 1, 0};
        }else{
          nonParrallelVec = {1, 0, 0};
        }
        EigenVector2 = crossProduct(nonZeroColl, nonParrallelVec);
        break;
      }
    }
    EigenVector3 = crossProduct(EigenVector1, EigenVector2);

    EigenVector1 = EigenVector1/EigenVector1.modulo();
    EigenVector2 = EigenVector2/EigenVector2.modulo();
    EigenVector3 = EigenVector3/EigenVector3.modulo();

    *EigenValues = eigVals;
    *EigenVectors = {EigenVector1, EigenVector2, EigenVector3};

    return;
  }

  EigenVector3 = crossProduct(EigenVector1, EigenVector2);

  EigenVector1 = EigenVector1/EigenVector1.modulo();
  EigenVector2 = EigenVector2/EigenVector2.modulo();
  EigenVector3 = EigenVector3/EigenVector3.modulo();

  *EigenValues = eigVals;
  *EigenVectors = {EigenVector1, EigenVector2, EigenVector3};

  return;
}


// calculator
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

//helperfunctions
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

double rbbNAnoder::Norm(VectorGeneric<3> vec){
  double norm = vec.modulo();
  return norm;
}

VectorGeneric<3> rbbNAnoder::Normalize(VectorGeneric<3> vec){
  double norm = vec.modulo();
  VectorGeneric<3> normalized = vec/norm;
  return normalized;
}

VectorGeneric<3> rbbNAnoder::AxisRotation(VectorGeneric<3> v, VectorGeneric<3> k, double theta){
  VectorGeneric<3> vrot = v*cos(theta) + crossProduct(k,v)*sin(theta) + k*dotProduct(k,v)*(1-cos(theta));
  return vrot;
}


vector<VectorGeneric<3>> rbbNAnoder::RotationMatrix(vector<VectorGeneric<3>> frame1, vector<VectorGeneric<3>> frame2){

  vector<VectorGeneric<3>> Q(3, Vector(0,0,0));
  for(int i = 0; i<3; i++){
    for(int j = 0; j<3; j++){
      Q[i][j] = 0;
      for(int k = 0; k<3; k++){
        Q[i][j] += frame2[k][j]*frame1[k][i];
        //dotProduct(frame1[i],frame2[j]); //altered 13.14.05 matrix product indices verwisseld
      }
    }
  }

  return Q;
}

VectorGeneric<3> rbbNAnoder::RotationAxis(vector<VectorGeneric<3>> Q){

  VectorGeneric<3> axis;
  axis[0] = Q[1][2]-Q[2][1];
  axis[1] = Q[2][0]-Q[0][2];
  axis[2] = Q[0][1]-Q[1][0];

  return axis;
}

double rbbNAnoder::RotationAngle(vector<VectorGeneric<3>> Q){

  double cost=(Q[0][0]+Q[1][1]+Q[2][2]-1)/2;
  if(-1>cost){cost = -0.99999999999999;}
  if(1<cost){cost = 0.99999999999999;}
  double theta=acos(cost);

  return theta;
}

VectorGeneric<3> rbbNAnoder::RotationVector(vector<VectorGeneric<3>> Q){
  VectorGeneric<3> Axis, axis;
  double theta;

  Axis = RotationAxis(Q);
  axis = Normalize(Axis);
  theta = RotationAngle(Q);

  return theta*axis;
}

vector<VectorGeneric<3>> rbbNAnoder::midFrame(vector<VectorGeneric<3>> frame1, VectorGeneric<3> RotationVector){
  vector<VectorGeneric<3>> mid(3, Vector(0,0,0));
  double theta = RotationVector.modulo();
  VectorGeneric<3> axis = RotationVector/theta;

  for(int i=0; i<3; i++){
    mid[i]=AxisRotation(frame1[i], axis, theta/2); //altered last 13.15 replaced -theta by theta
    mid[i]=mid[i]/mid[i].modulo();
  }

  return mid;
}

vector<VectorGeneric<3>> rbbNAnoder::BaseFrame(VectorGeneric<3> glycosidic, VectorGeneric<3> internal){
  vector<VectorGeneric<3>> frame(3, Vector(0,0,0));
  VectorGeneric<3> normalVector, longVector, shortVector, Gly, Int;
  double normnormal, normlong, normshort, normgly, normint;

  normgly=glycosidic.modulo();
  normint=internal.modulo();

  Gly=glycosidic/normgly;
  Int=internal/normint;

  normalVector=crossProduct(Gly, Int);
  normnormal=normalVector.modulo();
  frame[2] = normalVector/normnormal;
  
  longVector = AxisRotation(Gly, frame[2], -0.9496336460101146); // altered in 14.20 version (angle accuracy increased)
  normlong=longVector.modulo();
  frame[1] = longVector/normlong;

  shortVector = crossProduct(frame[1], frame[2]); // altered in 14.20 version (vectors swapped)
  normshort=shortVector.modulo();
  frame[0] = shortVector/normshort;

  return frame;

}

VectorGeneric<3> rbbNAnoder::RefPoint(VectorGeneric<3> glycosidic, VectorGeneric<3> normal, VectorGeneric<3> nitrogen){
  VectorGeneric<3> displacement, position;

  displacement = AxisRotation( glycosidic/glycosidic.modulo(), normal, 2.4691172928);
  position = nitrogen + 0.4702*(displacement/displacement.modulo());
  return position;

}


//actual calculation
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

void rbbNAnoder::calculate(){


 // pbc handling
  if(pbc){makeWhole();}

 // 

 // initialize basic counter and numbers
  int i, j, l, k, n, N, M, x;
  int npairs, nbases, nsteps, natoms;  // global numbers
  int base;
 // initialize dummys to set size of other varibles
  VectorGeneric<3> Zero3 = Vector(0, 0, 0);
  vector<double> Zero10(10, 0.0);
  vector<VectorGeneric<3>> Zero2x3(2, Vector(0, 0, 0)), Zero3x3(3, Vector(0, 0, 0)), Zero10x3(10, Vector(0, 0, 0));
  vector<vector<VectorGeneric<3>>> Zero2x2x3(2, Zero2x3), Zero3x3x3(3, Zero3x3), Zero2x3x3(2, Zero3x3);
  vector<vector<vector<VectorGeneric<3>>>> Zero3x3x3x3(3, Zero3x3x3), Zero2x3x3x3(2, Zero3x3x3), Zero2x2x3x3(2, Zero2x3x3);
  vector<vector<vector<vector<VectorGeneric<3>>>>> Zero2x2x3x3x3(2, Zero2x3x3x3);

 //

 // get size of chain for initialization
  nbases = BASES.size();
  npairs = nbases/2;
  nsteps = npairs-1;
 //



 // initialize containers for information regarding the bases

  VectorGeneric<3> glycosidic, internal;  // important intermediate variables to get to the base frames

  vector<int> AtomsInBase(nbases, 0);
  vector<VectorGeneric<3>> BaseRefs(nbases, Vector(0, 0, 0)), BaseCenter(nbases, Vector(0, 0, 0));
  vector<vector<VectorGeneric<3>>> AtomsBases(nbases, Zero10x3), refAtoms(nbases, Zero3x3), Baseframes(nbases, Zero3x3);

 //

 // collect the atoms and all needed info on them
  N=0;
  for(base=0;base<nbases;base++){ // load the atoms of every base
    // the number of atoms of every base is set by the input (frame atoms first, then the remaining ring atoms when fitting)
    AtomsInBase[base] = ATOMSINBASE[base];
    AtomsBases[base].resize(AtomsInBase[base]);

    for (n = 0; n < AtomsInBase[base]; n++) {
      AtomsBases[base][n] = getPosition(N);
      N++;
    }

    if(FITTED){  // if fitting was requested fit every base and return the three relavant positions for the construction of the base frames
      fit(BASES[base], AtomsBases[base], &refAtoms[base][0], &refAtoms[base][1], &refAtoms[base][2]);
    }else{  // if no fitting was requested the first three atoms give the relevant positions for constructing the frames
      refAtoms[base] = {AtomsBases[base][0],AtomsBases[base][1],AtomsBases[base][2]};
    }
  }
  natoms = N; //identify the total number of atoms used
 //

 // create base frames

  for(base=0;base<nbases;base++){  // for every base create a referrence frame and point

    glycosidic=delta(refAtoms[base][1],refAtoms[base][0]);  // define the glycosidic bond
    internal=delta(refAtoms[base][1],refAtoms[base][2]);  // get the internal bond used in frame construction
        
    Baseframes[base] = BaseFrame(glycosidic, internal);  // construct the base frame
    BaseRefs[base] = RefPoint(glycosidic, Baseframes[base][2], refAtoms[base][1]); // the refference point is defined as a rotation of the glycsidic about the normal


    if((base%2) == 1){  // deal with the 3'->5', 5'->3' anti-symmetry making the tangents of opposing bases point in the same direction()
      Baseframes[base][2] = -1*Baseframes[base][2]; //making the tangents of opposing bases point in the same direction
      Baseframes[base][1] = -1*Baseframes[base][1]; //also making the e2 vectors (connecting backbones) not point against but "with" each other
    }

  }
 //    
      

  switch(rbbNAnoder::INPUTMODE){

 ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
 ///////////////////////////////////////////Pair//////////////////////////////////////////////////////////////////////////////////////// 
    case(pair):{
     //initialize

      // transformtion
      vector<VectorGeneric<3>> Pairframe = Zero3x3, TransformationMatrixPair = Zero3x3;
      VectorGeneric<3> RotationvectorPair = Vector(0, 0, 0), pairTranslation = Vector(0, 0, 0);

      
      // output vars
      double buckle, propeller, opening, shear, stretch, stagger;
      //output pointers
      Value* valuebuckle; Value* valuepropeller; Value* valueopening;
      Value* valueshear; Value* valuestretch; Value* valuestagger;

      //calculate

      TransformationMatrixPair = RotationMatrix(Baseframes[0], Baseframes[1]);  // the rotation matrix that transforms the left base to the right (given in the lab frame)
      RotationvectorPair = RotationVector(TransformationMatrixPair); // convert the rotation to axis angle representation
      Pairframe = midFrame(Baseframes[0], RotationvectorPair); // find the frame halfway between the two base frames
      pairTranslation = BaseRefs[1]-BaseRefs[0];  // Calculate the translation vector between the bases


      // final calculation

      buckle = INTRAPAIRSIGN*dotProduct(RotationvectorPair,Pairframe[0]);
      propeller = INTRAPAIRSIGN*dotProduct(RotationvectorPair,Pairframe[1]);
      opening = INTRAPAIRSIGN*dotProduct(RotationvectorPair,Pairframe[2]);

      shear = INTRAPAIRSIGN*dotProduct(pairTranslation,Pairframe[0]);
      stretch = INTRAPAIRSIGN*dotProduct(pairTranslation,Pairframe[1]);
      stagger = INTRAPAIRSIGN*dotProduct(pairTranslation,Pairframe[2]);


      // output handling
      valuebuckle=getPntrToComponent("buckle");
      valuepropeller=getPntrToComponent("propeller");
      valueopening=getPntrToComponent("opening");

      valueshear=getPntrToComponent("shear");
      valuestretch=getPntrToComponent("stretch");
      valuestagger=getPntrToComponent("stagger");


      valuebuckle->set(buckle); 
      valuepropeller->set(propeller); 
      valueopening->set(opening);
 
      valueshear->set(shear); 
      valuestretch->set(stretch); 
      valuestagger->set(stagger);

      break;
    }
 ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
 ///////////////////////////////////////////Step////////////////////////////////////////////////////////////////////////////////////////      
    case(step):{  // to be redone (simplified) from Sequence mode
      //initialize
      int pair;  // counters

      double tilt, roll, twist, shift, slide, rise;  // output Steps
      // information related to bases
      vector<int> AtomsInPair(2,0);

      // information on Pairs and Steps
      vector<vector<VectorGeneric<3>>> Pairframes(2, Zero3x3), TransformationMatrixPair(2, Zero3x3);
      vector<VectorGeneric<3>> Stepframe(3, Vector(0, 0, 0)), TransformationMatrixStep(3, Vector(0, 0, 0)), PairCenter(2, Vector(0, 0, 0)), RotationvectorPair(2, Vector(0, 0, 0));
      VectorGeneric<3> RotationvectorStep = Vector(0, 0, 0) ; VectorGeneric<3> stepTranslations = Vector(0, 0, 0) ;

      
     // initialize pointers for output
      Value* valuetilt;Value* valueroll;Value* valuetwist;
      Value* valueshift;Value* valueslide;Value* valuerise;

     //calculate
      for(pair=0;pair<2;pair++){ //input of loop is two base frames, output are the rotation and translation vector between them and their mid frame, appropriate derivatives are also set
        TransformationMatrixPair[pair] = RotationMatrix(Baseframes[2*pair], Baseframes[2*pair+1]);  // the rotation matrix that transforms the left base to the right (given in the lab frame)
        RotationvectorPair[pair] = RotationVector(TransformationMatrixPair[pair]); // convert the rotation to axis angle representation
        Pairframes[pair] = midFrame(Baseframes[2*pair], RotationvectorPair[pair]); // find the frame halfway between the two base frames
      }
   
      TransformationMatrixStep = RotationMatrix(Pairframes[0], Pairframes[1]);
      RotationvectorStep = RotationVector(TransformationMatrixStep);
      Stepframe = midFrame(Pairframes[0], RotationvectorStep);
      stepTranslations = 0.5*(BaseRefs[2]+BaseRefs[3] - BaseRefs[0]-BaseRefs[1]);

     //final calculation

      tilt = dotProduct(RotationvectorStep,Stepframe[0]);
      roll = dotProduct(RotationvectorStep,Stepframe[1]);
      twist = dotProduct(RotationvectorStep,Stepframe[2]);

      shift = dotProduct(stepTranslations,Stepframe[0]);
      slide = dotProduct(stepTranslations,Stepframe[1]);
      rise = dotProduct(stepTranslations,Stepframe[2]);
    
     //output
      valuetilt=getPntrToComponent("tilt");
      valueroll=getPntrToComponent("roll");
      valuetwist=getPntrToComponent("twist");
        
      valueshift=getPntrToComponent("shift");
      valueslide=getPntrToComponent("slide");
      valuerise=getPntrToComponent("rise");

      valuetilt->set(tilt); 
      valueroll->set(roll); 
      valuetwist->set(twist);
 
      valueshift->set(shift);         
      valueslide->set(slide); 
      valuerise->set(rise);
      	
      break;
    }
 ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
 /////////////////////////////////////////Sequence//////////////////////////////////////////////////////////////////////////////////////

    case(sequence):{
     //initialize
      //define needed variables

      int pair, base, step;  // counters

     //

     //set size of vector variables and initialize correctly

      // dummys to set size of other varibles

      vector<double> tilt(nsteps, 0), roll(nsteps, 0), twist(nsteps, 0), shift(nsteps, 0), slide(nsteps, 0), rise(nsteps, 0);  // output Steps
      vector<double> buckle(npairs, 0), propeller(npairs, 0), opening(npairs, 0), shear(npairs, 0), stretch(npairs, 0), stagger(npairs, 0); // output Pairs

      // information related to bases

      // information on Pairs and Steps
      vector<vector<VectorGeneric<3>>> Pairframes(npairs, Zero3x3), Stepframes(nsteps, Zero3x3), TransformationMatrixPair(npairs, Zero3x3), TransformationMatrixStep(nsteps, Zero3x3);
      vector<VectorGeneric<3>> RotationvectorPair(npairs, Vector(0, 0, 0)), pairTranslations(npairs, Vector(0, 0, 0)), RotationvectorStep(nsteps, Vector(0, 0, 0)), stepTranslations(nsteps, Vector(0, 0, 0));

     //
      
     // initialize pointers for output
      vector<Value*> valuestilt, valuesroll, valuestwist;
      vector<Value*> valuesshift, valuesslide, valuesrise;
      valuestilt.resize(nsteps); valuesroll.resize(nsteps); valuestwist.resize(nsteps); 
      valuesshift.resize(nsteps); valuesslide.resize(nsteps); valuesrise.resize(nsteps);

      vector<Value*> valuesbuckle, valuespropeller, valuesopening;
      vector<Value*> valuesshear, valuesstretch, valuesstagger;
      valuesbuckle.resize(npairs); valuespropeller.resize(npairs); valuesopening.resize(npairs); 
      valuesshear.resize(npairs); valuesstretch.resize(npairs); valuesstagger.resize(npairs);

     //

     // a diagram for refference:

      //  Left    High    Right
      //   ||              ||
      //   ||==2  pair  3==||
      //   ||              || 
      //   ||     Step     ||
      //   ||              ||
      //   ||==0  pair  1==|| 
      //   ||              ||
      //  Left    Low     Right
      //  frame1(pair) = Left, frame1(Step) = Low

     //


     // apply rodrigues to frames

      for(pair=0;pair<npairs;pair++){ //input of loop is two base frames, output are the rotation and translation vector between them and their mid frame, appropriate derivatives are also set
        TransformationMatrixPair[pair] = RotationMatrix(Baseframes[2*pair], Baseframes[2*pair+1]);  // the rotation matrix that transforms the left base to the right (given in the lab frame)
        RotationvectorPair[pair] = RotationVector(TransformationMatrixPair[pair]); // convert the rotation to axis angle representation
        Pairframes[pair] = midFrame(Baseframes[2*pair], RotationvectorPair[pair]); // find the frame halfway between the two base frames
        pairTranslations[pair] = BaseRefs[2*pair+1]-BaseRefs[2*pair];  // Calculate the translation vector between the bases
      }
   
  
      for(step=0;step<nsteps;step++){ //input of loop is two pair frames, output is the rotation and translation vector between them and their mid frame, appropriate derivatives are also set
        TransformationMatrixStep[step] = RotationMatrix(Pairframes[step], Pairframes[step+1]);
        RotationvectorStep[step] = RotationVector(TransformationMatrixStep[step]);
        Stepframes[step] = midFrame(Pairframes[step], RotationvectorStep[step]);
        stepTranslations[step] = 0.5*(BaseRefs[2*step+2]+BaseRefs[2*step+3] - BaseRefs[2*step]-BaseRefs[2*step+1]);
      }

     // calculate parameters
 
      for(pair=0;pair<npairs;pair++){
        buckle[pair] = INTRAPAIRSIGN*dotProduct(RotationvectorPair[pair],Pairframes[pair][0]);
        propeller[pair] = INTRAPAIRSIGN*dotProduct(RotationvectorPair[pair],Pairframes[pair][1]);
        opening[pair] = INTRAPAIRSIGN*dotProduct(RotationvectorPair[pair],Pairframes[pair][2]);

        shear[pair] = INTRAPAIRSIGN*dotProduct(pairTranslations[pair],Pairframes[pair][0]);
        stretch[pair] = INTRAPAIRSIGN*dotProduct(pairTranslations[pair],Pairframes[pair][1]);
        stagger[pair] = INTRAPAIRSIGN*dotProduct(pairTranslations[pair],Pairframes[pair][2]);
      }

      
      for(step=0;step<nsteps;step++){
        tilt[step] = dotProduct(RotationvectorStep[step],Stepframes[step][0]);
        roll[step] = dotProduct(RotationvectorStep[step],Stepframes[step][1]);
        twist[step] = dotProduct(RotationvectorStep[step],Stepframes[step][2]);

        shift[step] = dotProduct(stepTranslations[step],Stepframes[step][0]);
        slide[step] = dotProduct(stepTranslations[step],Stepframes[step][1]);
        rise[step] = dotProduct(stepTranslations[step],Stepframes[step][2]);
      }
      
     //
     //   output handling

      for(step=0;step<nsteps;step++){      
      	valuestilt[step]=getPntrToComponent("tilt"+to_string(step));
      	valuesroll[step]=getPntrToComponent("roll"+to_string(step));
      	valuestwist[step]=getPntrToComponent("twist"+to_string(step));
        
      	valuesshift[step]=getPntrToComponent("shift"+to_string(step));
      	valuesslide[step]=getPntrToComponent("slide"+to_string(step));
      	valuesrise[step]=getPntrToComponent("rise"+to_string(step));

        valuestilt[step]->set(tilt[step]); 
        valuesroll[step]->set(roll[step]); 
        valuestwist[step]->set(twist[step]);
 
        valuesshift[step]->set(shift[step]);         
        valuesslide[step]->set(slide[step]); 
        valuesrise[step]->set(rise[step]);
      }

      for(pair=0;pair<npairs;pair++){
        valuesbuckle[pair]=getPntrToComponent("buckle"+to_string(pair));
        valuespropeller[pair]=getPntrToComponent("propeller"+to_string(pair));
        valuesopening[pair]=getPntrToComponent("opening"+to_string(pair));

        valuesshear[pair]=getPntrToComponent("shear"+to_string(pair));
        valuesstretch[pair]=getPntrToComponent("stretch"+to_string(pair));
        valuesstagger[pair]=getPntrToComponent("stagger"+to_string(pair));


        valuesbuckle[pair]->set(buckle[pair]); 
        valuespropeller[pair]->set(propeller[pair]); 
        valuesopening[pair]->set(opening[pair]);
 
        valuesshear[pair]->set(shear[pair]); 
        valuesstretch[pair]->set(stretch[pair]); 
        valuesstagger[pair]->set(stagger[pair]);
       
      }

     //
     // end
      break;
    }
  }

}



} // colvar
} // PLMD



