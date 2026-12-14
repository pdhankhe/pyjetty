%module ecorrel
%include "std_vector.i"
%template(DoubleVector) std::vector<double>;
%template(IntVector) std::vector<int>;
%{
	#define SWIG_FILE_WITH_INIT
 	#include <fastjet/PseudoJet.hh>
	#define SWIG
	#include "ecorrel.hh"
%}

// turn C++ exceptions (e.g. charge/particle size mismatch) into Python RuntimeError instead of aborting
%include "exception.i"
%exception {
	try { $action }
	catch (const std::exception &e) { SWIG_exception(SWIG_RuntimeError, e.what()); }
}

%include "ecorrel.hh"
