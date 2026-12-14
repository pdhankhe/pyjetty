#ifndef __PYJETTY_ECORREL_HH
#define __PYJETTY_ECORREL_HH

#include <vector>
#include <fastjet/PseudoJet.hh>
namespace EnergyCorrelators
{
	class CorrelatorsContainer
	{
		public:
			CorrelatorsContainer();
			virtual ~CorrelatorsContainer();
			void addwr(const double &w, const double &r);
			void addwr(const double &w, const double &r, const int &indx1, const int &indx2);
			void clear();
			std::vector<double> *weights();
			std::vector<double> *rs(); // return the pointer to the list of pair distances
			std::vector<double> *rxw();
			std::vector<int> *indices1(); // indices of object 1 in the pair
			std::vector<int> *indices2(); // indices of object 2 in the pair

			const double *wa();
			const double *ra();

		private:
			std::vector<double> fr; // list of pair distances
			std::vector<double> fw; // list of pair weights
			std::vector<double> frxw;
			std::vector<int> findx1;
			std::vector<int> findx2;
	};

	class CorrelatorBuilder
	{
		public:
			CorrelatorBuilder();
			// note by default we use energy correlators - one could use different weighting... future: pass as a param
			CorrelatorBuilder(const std::vector<fastjet::PseudoJet> &parts, const double &scale, const int &nmax, const int &power, const double dphi_cut, const double deta_cut);
			CorrelatorBuilder(const std::vector<fastjet::PseudoJet> &parts_A, const std::vector<fastjet::PseudoJet> &parts_B, const double &scale, const int &nmax, const int &power, const double dphi_cut, const double deta_cut);
            // CorrelatorBuilder(const std::vector<fastjet::PseudoJet> &parts, const std::vector<fastjet::PseudoJet> Dmeson, const double &scale, const int &nmax, const int &power, const double dphi_cut, const double deta_cut);
			// CorrelatorBuilder(const std::vector<fastjet::PseudoJet> &parts, const fastjet::PseudoJet Dmeson, const fastjet::PseudoJet softpion,  const double &scale, const int &nmax, const int &power, const double dphi_cut, const double deta_cut);
			CorrelatorBuilder(const std::vector<fastjet::PseudoJet> &parts, const fastjet::PseudoJet Dmeson, const fastjet::PseudoJet softpion,  const double &scale, const int &nmax, const int &power, const double dphi_cut, const double deta_cut, const bool includeDmeson);
			CorrelatorBuilder(const fastjet::PseudoJet Dmeson, const fastjet::PseudoJet softpion,  const double &scale, const int &nmax, const int &power, const double dphi_cut, const double deta_cut, const bool includeDmeson);
			CorrelatorsContainer *correlator(int n);
			virtual ~CorrelatorBuilder();

			bool ApplyDeltaPhiRejection(const double dphi_cut, const double q1, const double q2, const double pt1, const double pt2, const double phi12);
			bool ApplyDeltaEtaRejection(const double deta_cut, const double eta12);

		private:
			int fncmax;
			std::vector<CorrelatorsContainer*> fec;
	};

	std::vector<fastjet::PseudoJet> constituents_as_vector(const fastjet::PseudoJet &jet);

	// ---- track charge stored on the particle itself ----
	// The charge is attached to the PseudoJet as fastjet user info, so it is kept
	// when the particle is copied, clustered/reclustered or put in a vector.
	// Together with the charge we store the sign of the solenoid field (L3
	// polarity) of the run the particle comes from (+1 / -1): the dphi* cut
	// depends on q * Bz, so it is needed to know which pairs bend towards
	// each other.
	// In C++:   if (p.has_user_info<ChargeInfo>()) q = p.user_info<ChargeInfo>().q();
	// In Python: ecorrel.set_charge(pj, q, bfield_sign); ecorrel.has_charge(pj);
	//            ecorrel.charge(pj); ecorrel.bfield_sign(pj)
	// Note: a PseudoJet has a single user-info slot, so set_charge replaces any
	// other user info (e.g. set_python_info) on that particle.
#ifndef SWIG
	class ChargeInfo : public fastjet::PseudoJet::UserInfoBase
	{
		public:
			ChargeInfo(int q, int bsign = 1) : fq(q), fbsign(bsign) {;}
			int q() const { return fq; }
			int bfield_sign() const { return fbsign; }
		private:
			int fq;
			int fbsign;
	};
#endif
	void set_charge(fastjet::PseudoJet &p, const int q, const int bfield_sign = 1);
	bool has_charge(const fastjet::PseudoJet &p);
	int charge(const fastjet::PseudoJet &p); // throws if the particle has no charge set
	int bfield_sign(const fastjet::PseudoJet &p); // throws if the particle has no charge set

	std::vector<fastjet::PseudoJet> merge_signal_background_pjvectors(const std::vector<fastjet::PseudoJet> &signal, 
																	  const std::vector<fastjet::PseudoJet> &background,
																	  const double pTcut,
																	  const int bg_index_start);
};

#endif
