#include "ecorrel.hh"
#include <cmath>
#include <stdexcept>
#include <fastjet/Selector.hh>
#include <iostream>
using namespace std;

namespace EnergyCorrelators
{
    CorrelatorsContainer::CorrelatorsContainer()
    : fr()
    , fw()
    , frxw()
    , findx1()
    , findx2()
    {
        ;
    }
    
    CorrelatorsContainer::~CorrelatorsContainer()
    {
        ;
    }

    void CorrelatorsContainer::clear()
    {
        fw.clear();
        fr.clear();
        frxw.clear();
    }

    void CorrelatorsContainer::addwr(const double &w, const double &r)
    {
	cout << "weight pushed = " << w <<endl;
	cout << "distance pushed = " << r <<endl;
        fw.push_back(w);
        fr.push_back(r);
    }

    void CorrelatorsContainer::addwr(const double &w, const double &r, const int &indx1, const int &indx2)
    {

	fr.push_back(r);
        fw.push_back(w);
	findx1.push_back(indx1);
        findx2.push_back(indx2);
    }

    std::vector<double> *CorrelatorsContainer::weights()
    {
        return &fw;
    }

    std::vector<double> *CorrelatorsContainer::rs()
    {
        return &fr;
    }

    std::vector<int> *CorrelatorsContainer::indices1()
    {
        return &findx1;
    }

    std::vector<int> *CorrelatorsContainer::indices2()
    {
        return &findx2;
    }

    const double *CorrelatorsContainer::wa()
    {
        return &fw[0];
    }

    const double *CorrelatorsContainer::ra()
    {
        return &fr[0];
    }

    std::vector<double> *CorrelatorsContainer::rxw()
    {
        frxw.clear();
        for (size_t i = 0; i < fr.size(); i++)
        {
            frxw.push_back(fr[i] * fw[i]);
        }
        return &frxw;
    }

    std::vector<fastjet::PseudoJet> constituents_as_vector(const fastjet::PseudoJet &jet)
    {
        std::vector<fastjet::PseudoJet> _v;
        for (auto &c : jet.constituents())
        {
            _v.push_back(c);
        }
        return _v;
    }

    void set_charge(fastjet::PseudoJet &p, const int q, const int bfield_sign)
    {
        if (bfield_sign != 1 && bfield_sign != -1)
        {
            throw std::invalid_argument("ecorrel::set_charge(): bfield_sign must be +1 or -1");
        }
        p.set_user_info(new ChargeInfo(q, bfield_sign)); // fastjet takes ownership (shared pointer)
    }

    int bfield_sign(const fastjet::PseudoJet &p)
    {
        if (!has_charge(p))
        {
            throw std::runtime_error("ecorrel::bfield_sign(): no charge set on this PseudoJet (use set_charge)");
        }
        return p.user_info<ChargeInfo>().bfield_sign();
    }

    bool has_charge(const fastjet::PseudoJet &p)
    {
        return p.has_user_info<ChargeInfo>();
    }

    int charge(const fastjet::PseudoJet &p)
    {
        if (!has_charge(p))
        {
            throw std::runtime_error("ecorrel::charge(): no charge set on this PseudoJet (use set_charge)");
        }
        return p.user_info<ChargeInfo>().q();
    }

    // Pair-level track-merging cut used by the CorrelatorBuilder constructors.
    // Returns true if the pair should be REJECTED, i.e. it lies inside the
    // |deta| < deta_cut AND |dphi*| < dphi_cut window (if only one of the cuts
    // is on, only that one is applied; cut values <= -1 mean "off").
    // dphi* uses the charges and field polarity stored on the particles
    // (set_charge); if either particle has no charge, it falls back to the old
    // dummy q1 = q2 = +1, |dphi|, positive field.
    // dphi* depends only on q * Bz, so the field sign is applied by passing
    // q * bfield_sign to ApplyDeltaPhiRejection (which uses Bz = +5 kG).
    static bool reject_pair(CorrelatorBuilder &cb, const fastjet::PseudoJet &p1, const fastjet::PseudoJet &p2, const double dphi_cut, const double deta_cut)
    {
        const bool _use_dphi = dphi_cut > -1;
        const bool _use_deta = deta_cut > -1;
        if (!_use_dphi && !_use_deta)
            return false;
        bool _in_dphi = true;
        bool _in_deta = true;
        if (_use_dphi)
        {
            double _phi12 = 0;
            int _q1 = 1;
            int _q2 = 1;
            if (has_charge(p1) && has_charge(p2))
            {
                _q1 = charge(p1) * bfield_sign(p1);
                _q2 = charge(p2) * bfield_sign(p2);
                _phi12 = p2.delta_phi_to(p1); // signed phi1 - phi2 in [-pi, pi] (delta_phi_to returns other.phi - this.phi)
            }
            else
            {
                _phi12 = fabs(p1.delta_phi_to(p2)); // old behaviour (no charge info)
            }
            _in_dphi = !cb.ApplyDeltaPhiRejection(dphi_cut, _q1, _q2, p1.pt(), p2.pt(), _phi12);
        }
        if (_use_deta)
        {
            _in_deta = !cb.ApplyDeltaEtaRejection(deta_cut, p1.eta() - p2.eta());
        }
        return _in_dphi && _in_deta;
    }

    CorrelatorBuilder::CorrelatorBuilder()
    : fec()
    , fncmax(0)
    {
        ;
    }

    CorrelatorBuilder::CorrelatorBuilder(const std::vector<fastjet::PseudoJet> &parts,  const double &scale, const int &nmax, const int &power, const double dphi_cut = -9999, const double deta_cut = -9999)
    : fec()
    , fncmax(nmax)
    {
        // std::cout << "Initializing n point correlator with power " << power << " for " << parts.size() << " paritlces" << std::endl;
        if (fncmax < 2)
        {
            throw std::overflow_error("asking for n-point correlator with n < 2?");
        }
        if (fncmax > 5)
        {
            throw std::overflow_error("max n for n-point correlator is currently 4");
        }
        for (int i = 0; i < fncmax - 2 + 1; i++)
        {
            fec.push_back(new CorrelatorsContainer());
        }
        for (size_t i = 0; i < parts.size(); i++)
        {
            for (size_t j = 0; j < parts.size(); j++)
            {
                // track-merging cut: reject if |deta| < deta_cut AND |dphi*| < dphi_cut (charges from set_charge)
                if ( reject_pair(*this, parts[i], parts[j], dphi_cut, deta_cut) ) continue;
                // double _d12 = parts[i].delta_R(parts[j]);
                double _d12 = std::sqrt(std::pow(parts[i].delta_phi_to(parts[j]),2) + std::pow(parts[i].eta() - parts[j].eta(), 2));


		double _w2 = 0;
	
		// for dmeson the weight is calculated as mT = sqrt(m*m+pT*pT)
		// for i = j the RL=0
		// currently counting the pairs twice
		// future check the indices of track which is Dmeson and then assign the weight	
        _w2 = parts[i].perp() * parts[j].perp() / std::pow(scale, 2);
                
		_w2 = pow(_w2, power);
		fec[2 - 2]->addwr(_w2, _d12, i, j); // save weight, distance and indices of the pair
		
		if (fncmax < 3)
                    continue;
                for (size_t k = 0; k < parts.size(); k++)
                {
                    // double _d13 = parts[i].delta_R(parts[k]);
                    // double _d23 = parts[j].delta_R(parts[k]);
                    double _d13 = std::sqrt(std::pow(parts[i].delta_phi_to(parts[k]),2) + std::pow(parts[i].eta() - parts[k].eta(), 2));
                    double _d23 = std::sqrt(std::pow(parts[j].delta_phi_to(parts[k]),2) + std::pow(parts[j].eta() - parts[k].eta(), 2));
                    double _w3 = parts[i].perp() * parts[j].perp() * parts[k].perp() / std::pow(scale, 3);
                    _w3 = pow(_w3, power);
                    double _d3max = std::max({_d12, _d13, _d23});
                    if (fabs(_d3max-_d12)<1E-5) fec[3 - 2]->addwr(_w3, _d3max, i, j);
                    if (fabs(_d3max-_d13)<1E-5) fec[3 - 2]->addwr(_w3, _d3max, i, k);
                    if (fabs(_d3max-_d23)<1E-5) fec[3 - 2]->addwr(_w3, _d3max, j, k);
                    if (fncmax < 4)
                        continue;
                    for (size_t l = 0; l < parts.size(); l++)
                    {
                        // double _d14 = parts[i].delta_R(parts[l]);
                        // double _d24 = parts[j].delta_R(parts[l]);
                        // double _d34 = parts[k].delta_R(parts[l]);
                        double _d14 = std::sqrt(std::pow(parts[i].delta_phi_to(parts[l]),2) + std::pow(parts[i].eta() - parts[l].eta(), 2));
                        double _d24 = std::sqrt(std::pow(parts[j].delta_phi_to(parts[l]),2) + std::pow(parts[j].eta() - parts[l].eta(), 2));
                        double _d34 = std::sqrt(std::pow(parts[k].delta_phi_to(parts[l]),2) + std::pow(parts[k].eta() - parts[l].eta(), 2));                    
                        double _w4 = parts[i].perp() * parts[j].perp() * parts[k].perp() * parts[l].perp() / std::pow(scale, 4);
                        _w4 = pow(_w4, power);
                        double _d4max = std::max({_d12, _d13, _d23, _d14, _d24, _d34});
                        if (fabs(_d4max-_d12)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, i, j);
                        if (fabs(_d4max-_d13)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, i, k);
                        if (fabs(_d4max-_d23)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, j, k);
                        if (fabs(_d4max-_d14)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, i, l);
                        if (fabs(_d4max-_d24)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, j, l);
                        if (fabs(_d4max-_d34)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, k, l);
                        if (fncmax < 5)
                            continue;
                        for (size_t m = 0; m < parts.size(); m++)
                        {
                            // double _d15 = parts[i].delta_R(parts[m]);
                            // double _d25 = parts[j].delta_R(parts[m]);
                            // double _d35 = parts[k].delta_R(parts[m]);
                            // double _d45 = parts[l].delta_R(parts[m]);
                            double _d15 = std::sqrt(std::pow(parts[i].delta_phi_to(parts[m]),2) + std::pow(parts[i].eta() - parts[m].eta(), 2));
                            double _d25 = std::sqrt(std::pow(parts[j].delta_phi_to(parts[m]),2) + std::pow(parts[j].eta() - parts[m].eta(), 2));
                            double _d35 = std::sqrt(std::pow(parts[k].delta_phi_to(parts[m]),2) + std::pow(parts[k].eta() - parts[m].eta(), 2));
                            double _d45 = std::sqrt(std::pow(parts[l].delta_phi_to(parts[m]),2) + std::pow(parts[l].eta() - parts[m].eta(), 2));
                            double _w5 = parts[i].perp() * parts[j].perp() * parts[k].perp() * parts[l].perp() * parts[m].perp() / std::pow(scale, 5);
                            _w5 = pow(_w5, power);
                            double _d5max = std::max({_d12, _d13, _d23, _d14, _d24, _d34, _d15, _d25, _d35, _d45});
                            fec[5 - 2]->addwr(_w5, _d5max); // the indices not filled for 5-point yet
                        }
                    }
                }
            }
        }
    }

    CorrelatorBuilder::CorrelatorBuilder(const std::vector<fastjet::PseudoJet> &parts_A, const std::vector<fastjet::PseudoJet> &parts_B,  const double &scale, const int &nmax, const int &power, const double dphi_cut = -9999, const double deta_cut = -9999)
    : fec()
    , fncmax(nmax)
    {
        // std::cout << "Initializing n point correlator with power " << power << " for " << parts.size() << " paritlces" << std::endl;
        if (fncmax < 2)
        {
            throw std::overflow_error("asking for n-point correlator with n < 2?");
        }
        if (fncmax > 5)
        {
            throw std::overflow_error("max n for n-point correlator is currently 4");
        }
        for (int i = 0; i < fncmax - 2 + 1; i++)
        {
            fec.push_back(new CorrelatorsContainer());
        }
        for (size_t i = 0; i < parts_A.size(); i++)
        {
            for (size_t j = 0; j < parts_B.size(); j++)
            {
                // track-merging cut: reject if |deta| < deta_cut AND |dphi*| < dphi_cut (charges from set_charge)
                if ( reject_pair(*this, parts_A[i], parts_B[j], dphi_cut, deta_cut) ) continue;
                // double _d12 = parts_A[i].delta_R(parts_B[j]);
                double _d12 = std::sqrt(std::pow(parts_A[i].delta_phi_to(parts_B[j]),2) + std::pow(parts_A[i].eta() - parts_B[j].eta(), 2));
		
		
                double _w2 = 0;
            
                // for dmeson the weight is calculated as mT = sqrt(m*m+pT*pT)
                // for i = j the RL=0
                // currently counting the pairs twice
                // future check the indices of track which is Dmeson and then assign the weight	
                _w2 = parts_A[i].perp() * parts_B[j].perp() / std::pow(scale, 2);
                        
                _w2 = pow(_w2, power);
                fec[2 - 2]->addwr(_w2, _d12, i, j); // save weight, distance and indices of the pair
                fec[2 - 2]->addwr(_w2, _d12, j, i); // do it a second time to fill BA pairs as well as AB pairs
                
            }
        }
    }

    /*
    CorrelatorBuilder::CorrelatorBuilder(const std::vector<fastjet::PseudoJet> &parts, const std::vector<fastjet::PseudoJet> Dmeson,  const double &scale, const int &nmax, const int &power, const double dphi_cut = -9999, const double deta_cut = -9999)
    : fec()
    , fncmax(nmax)
    {
        // std::cout << "Initializing n point correlator with power " << power << " for " << parts.size() << " paritlces" << std::endl;
        if (fncmax < 2)
        {
            throw std::overflow_error("asking for n-point correlator with n < 2?");
        }
        if (fncmax > 5)
        {
            throw std::overflow_error("max n for n-point correlator is currently 4");
        }
        for (int i = 0; i < fncmax - 2 + 1; i++)
        {
            fec.push_back(new CorrelatorsContainer());
        }
        for (size_t i = 0; i < parts.size(); i++)
        {
            for (size_t j = 0; j < parts.size(); j++)
            {
                double _phi12 = fabs(parts[i].delta_phi_to(parts[j])); // expecting delta_phi_to() to return values in [-pi, pi]
                double _eta12 = parts[i].eta() - parts[j].eta();
                if (dphi_cut > -1)
                { // if dphi_cut is on, apply it to pairs
                    double _pt1 = parts[i].pt();
                    double _pt2 = parts[j].pt();
                    int _q1 = 1; // FIX ME: just dummy (no charge info available yet in data and full sim)
                    int _q2 = 1;
                    if ( !ApplyDeltaPhiRejection(dphi_cut, _q1, _q2, _pt1, _pt2, _phi12) ) continue;
                }
                if (deta_cut > -1)
                { // if deta_cut is on, apply it to pairs
                    if ( !ApplyDeltaEtaRejection(deta_cut, _eta12) ) continue;
                }
                double _d12 = parts[i].delta_R(parts[j]);
        
        
        double _w2 = 0;
    
        // for dmeson the weight is calculated as mT = sqrt(m*m+pT*pT)
        // for i = j the RL=0
        // currently counting the pairs twice
        // future check the indices of track which is Dmeson and then assign the weight
        if (parts[i].delta_R(Dmeson[0]) == 0){
            _w2 = (std::sqrt(parts[i].m()*parts[i].m()+parts[i].perp()*parts[i].perp()) * parts[j].perp() / std::pow(scale, 2));
            }
        if (parts[j].delta_R(Dmeson[0]) == 0){
                        _w2 = (std::sqrt(parts[j].m()*parts[j].m()+parts[j].perp()*parts[j].perp()) * parts[i].perp() / std::pow(scale, 2));
                        }

        else  _w2 = parts[i].perp() * parts[j].perp() / std::pow(scale, 2);
                
        _w2 = pow(_w2, power);
        fec[2 - 2]->addwr(_w2, _d12, i, j); // save weight, distance and indices of the pair
        
        if (fncmax < 3)
                    continue;
                for (size_t k = 0; k < parts.size(); k++)
                {
                    double _d13 = parts[i].delta_R(parts[k]);
                    double _d23 = parts[j].delta_R(parts[k]);
                    double _w3 = parts[i].perp() * parts[j].perp() * parts[k].perp() / std::pow(scale, 3);
                    _w3 = pow(_w3, power);
                    double _d3max = std::max({_d12, _d13, _d23});
                    if (fabs(_d3max-_d12)<1E-5) fec[3 - 2]->addwr(_w3, _d3max, i, j);
                    if (fabs(_d3max-_d13)<1E-5) fec[3 - 2]->addwr(_w3, _d3max, i, k);
                    if (fabs(_d3max-_d23)<1E-5) fec[3 - 2]->addwr(_w3, _d3max, j, k);
                    if (fncmax < 4)
                        continue;
                    for (size_t l = 0; l < parts.size(); l++)
                    {
                        double _d14 = parts[i].delta_R(parts[l]);
                        double _d24 = parts[j].delta_R(parts[l]);
                        double _d34 = parts[k].delta_R(parts[l]);
                        double _w4 = parts[i].perp() * parts[j].perp() * parts[k].perp() * parts[l].perp() / std::pow(scale, 4);
                        _w4 = pow(_w4, power);
                        double _d4max = std::max({_d12, _d13, _d23, _d14, _d24, _d34});
                        if (fabs(_d4max-_d12)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, i, j);
                        if (fabs(_d4max-_d13)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, i, k);
                        if (fabs(_d4max-_d23)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, j, k);
                        if (fabs(_d4max-_d14)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, i, l);
                        if (fabs(_d4max-_d24)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, j, l);
                        if (fabs(_d4max-_d34)<1E-5) fec[4 - 2]->addwr(_w4, _d4max, k, l);
                        if (fncmax < 5)
                            continue;
                        for (size_t m = 0; m < parts.size(); m++)
                        {
                            double _d15 = parts[i].delta_R(parts[m]);
                            double _d25 = parts[j].delta_R(parts[m]);
                            double _d35 = parts[k].delta_R(parts[m]);
                            double _d45 = parts[l].delta_R(parts[m]);
                            double _w5 = parts[i].perp() * parts[j].perp() * parts[k].perp() * parts[l].perp() * parts[m].perp() / std::pow(scale, 5);
                            _w5 = pow(_w5, power);
                            double _d5max = std::max({_d12, _d13, _d23, _d14, _d24, _d34, _d15, _d25, _d35, _d45});
                            fec[5 - 2]->addwr(_w5, _d5max); // the indices not filled for 5-point yet
                        }
                    }
                }
            }
        }
    }
    */
    

    // correlate the soft pion from D* with other particles
    CorrelatorBuilder::CorrelatorBuilder(const std::vector<fastjet::PseudoJet> &parts, const fastjet::PseudoJet Dmeson, const fastjet::PseudoJet softpion,  const double &scale, const int &nmax, const int &power, const double dphi_cut = -9999, const double deta_cut = -9999, const bool includeDmeson = false)
    : fec()
    , fncmax(nmax)
    {
        // std::cout << "Initializing n point correlator with power " << power << " for " << parts.size() << " paritlces" << std::endl;
        if (fncmax < 2)
        {
            throw std::overflow_error("asking for n-point correlator with n < 2?");
        }
        if (fncmax > 3)
        {
            throw std::overflow_error("max n for n-point correlator is currently 2");
        }
        for (int i = 0; i < fncmax - 2 + 1; i++)
        {
            fec.push_back(new CorrelatorsContainer());
        }

        // if (softpion == NULL){
        //     throw std::overflow_error("no soft pion to correlate");
        // }

        //check what index of pion is
        int softpionindex = -1;

        for (size_t i = 0; i < parts.size(); i++)
        {
            if (parts[i].user_index() == softpion.user_index()) {
                // std::cout << "soft pion here" << std::endl;
                softpionindex = i;
                break;
            }
        }

        // bool autocorrelation = false;
        // std::cout << "There are " << parts.size() << " particles." << std::endl;
        for (size_t i = 0; i < parts.size(); i++)
        {
         

            // if we don't want to include the Dmeson
            if ( includeDmeson == false && (parts[i].user_index() == Dmeson.user_index()) ) {
                // std::cout << "Dmeson here" << Dmeson.user_index() << std::endl;
                continue;
            }

            double _phi12 = fabs(parts[i].delta_phi_to(softpion)); // expecting delta_phi_to() to return values in [-pi, pi]
            double _eta12 = parts[i].eta() - softpion.eta();
            if (dphi_cut > -1)
            { // if dphi_cut is on, apply it to pairs
                double _pt1 = parts[i].pt();
                double _pt2 = softpion.pt();
                int _q1 = 1; // FIX ME: just dummy (no charge info available yet in data and full sim)
                int _q2 = 1;
                if ( !ApplyDeltaPhiRejection(dphi_cut, _q1, _q2, _pt1, _pt2, _phi12) ) continue;
            }
            if (deta_cut > -1)
            { // if deta_cut is on, apply it to pairs
                if ( !ApplyDeltaEtaRejection(deta_cut, _eta12) ) continue;
            }
            // double _d12 = parts[i].delta_R(softpion);
            double _d12 = std::sqrt(std::pow(parts[i].delta_phi_to(softpion),2) + std::pow(parts[i].eta() - softpion.eta(), 2));
            double _w2 = 0;
    

            // make all pairs with the soft pion
            _w2 = parts[i].perp() * softpion.perp() / std::pow(scale, 2);
                    
            _w2 = pow(_w2, power);
            fec[2 - 2]->addwr(_w2, _d12, i, softpionindex); // save weight, distance and indices of the pair, 
                                                            // NOTE: I think softpionindex isprobably getting a lot of -1's

            //fill R_L twice, but only fill pion-pion correlation once
            if (parts[i].user_index() == softpion.user_index()) { //and autocorrelation == false) {
                // autocorrelation = true;
                continue;
            }
            
            fec[2 - 2]->addwr(_w2, _d12, i, softpionindex); // save weight, distance and indices of the pair
                
        
                
            // }
        }
    }

    // correlate only soft pion from D* with the D0
    CorrelatorBuilder::CorrelatorBuilder(const fastjet::PseudoJet Dmeson, const fastjet::PseudoJet softpion, const double &scale, const int &nmax, const int &power, const double dphi_cut = -9999, const double deta_cut = -9999, const bool includeDmeson = false)
    : fec()
    , fncmax(nmax)
    {
        // std::cout << "Initializing n point correlator with power " << power << " for " << parts.size() << " paritlces" << std::endl;
        if (fncmax < 2)
        {
            throw std::overflow_error("asking for n-point correlator with n < 2?");
        }
        if (fncmax > 3)
        {
            throw std::overflow_error("max n for n-point correlator is currently 2");
        }
        for (int i = 0; i < fncmax - 2 + 1; i++)
        {
            fec.push_back(new CorrelatorsContainer());
        }


        double _phi12 = fabs(Dmeson.delta_phi_to(softpion)); // expecting delta_phi_to() to return values in [-pi, pi]
        double _eta12 = Dmeson.eta() - softpion.eta();
        if (dphi_cut > -1)
        { // if dphi_cut is on, apply it to pairs
            double _pt1 = Dmeson.pt();
            double _pt2 = softpion.pt();
            int _q1 = 1; // FIX ME: just dummy (no charge info available yet in data and full sim)
            int _q2 = 1;
            if ( !ApplyDeltaPhiRejection(dphi_cut, _q1, _q2, _pt1, _pt2, _phi12) ) return;
        }
        if (deta_cut > -1)
        { // if deta_cut is on, apply it to pairs
            if ( !ApplyDeltaEtaRejection(deta_cut, _eta12) ) return;
        }
        // double _d12 = Dmeson.delta_R(softpion);
        double _d12 = std::sqrt(std::pow(Dmeson.delta_phi_to(softpion),2) + std::pow(Dmeson.eta() - softpion.eta(), 2));
        double _w2 = 0;

        // we want only pairs where we are matching the soft pion from D* to every other charged particle
        // so do not pair the D0 with the soft pion
        _w2 = Dmeson.perp() * softpion.perp() / std::pow(scale, 2);
                
        _w2 = pow(_w2, power);
        // save indices of Dmeson and soft pion as their unit_index(
        fec[2 - 2]->addwr(_w2, _d12, Dmeson.user_index(), softpion.user_index()); // save weight, distance and indices of the pair

        //fill R_L twice
        fec[2 - 2]->addwr(_w2, _d12, Dmeson.user_index(), softpion.user_index()); // save weight, distance and indices of the pair
                
        
                        
    }



    CorrelatorsContainer* CorrelatorBuilder::correlator(int n)
    {
        if (n > fncmax)
        {
            throw std::overflow_error("requesting n-point correlator with too large n");
        }
        if (n < 2)
        {
            throw std::overflow_error("requesting n-point correlator with n < 2?");
        }
        return fec[n - 2];
    }

    CorrelatorBuilder::~CorrelatorBuilder()
    {
        for (auto p : fec)
        {
            delete p;
        }
        fec.clear();
    }

    bool CorrelatorBuilder::ApplyDeltaPhiRejection(const double dphi_cut, const double q1, const double q2, const double pt1, const double pt2, const double phi12)
    {
        // phi* = phi + q*asin(-0.3*B[T]*R[m]/(2 pT)) = phi + q*asin(-0.015*B[kG]*R[m]/pT)
        // (same convention as ALICE O2 femto code). The field sign (polarity of
        // the run) enters through q1/q2 = charge * bfield_sign, see reject_pair().
        double R = 1.1; // reference radius for TPC [m]
        double Bz = 5.0; // magnitude of the ALICE solenoid field in kG (= 0.5 T)
        double phi_star = phi12 + q1*asin(-0.015*Bz*R/pt1) - q2*asin(-0.015*Bz*R/pt2);
        if ( fabs(phi_star)<dphi_cut ) return false;  
        return true;
    }

    bool CorrelatorBuilder::ApplyDeltaEtaRejection(const double deta_cut, const double eta12)
    {
        if ( fabs(eta12)<deta_cut ) return false;
        return true;
    }

	std::vector<fastjet::PseudoJet> merge_signal_background_pjvectors(const std::vector<fastjet::PseudoJet> &signal, 
																	  const std::vector<fastjet::PseudoJet> &background,
																      const double pTcut,
																	  const int bg_index_start)
    {
        std::vector<fastjet::PseudoJet> _vreturn;
        auto _selector = fastjet::SelectorPtMin(pTcut);
        auto _signal = _selector(signal);
        for (auto &_p : _signal)
        {
            _p.set_user_index(_p.user_index());
            _vreturn.push_back(_p);
        }
        auto _background = _selector(background);
        for (auto &_p : _background)
        {
            if (bg_index_start > 0)
            {
                int _index = &_p - &_background[0];
                _p.set_user_index(bg_index_start + _index);
            }
            else
            {
                _p.set_user_index(_p.user_index());
            }
            _vreturn.push_back(_p);
        }
        return _vreturn;
    }

}
