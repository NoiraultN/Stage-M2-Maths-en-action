#ifndef lot_H
#define lot_H


#include <memory>
#include <boost/random/mersenne_twister.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/gamma_distribution.hpp>
#include <boost/random/variate_generator.hpp>
#include <boost/random/binomial_distribution.hpp>
#include <boost/random/discrete_distribution.hpp>
#include <boost/random/poisson_distribution.hpp>
#include <boost/random/exponential_distribution.hpp>

class Lot {
        public:
                                            Lot();
                                            ~Lot();

            void                            setSeed(unsigned seed);
            double                          uniform();
            int                             randint(int low, int high);
            double                          normal();
            double                          gamma(double shape, double scale);
            double                          logUniform();
            int                             binomial(int n,double p);
            int                             poisson(double lambda);
            double                          exponential(double lambda);
            int                             discrete(std::vector<double> weights);

            typedef std::shared_ptr<Lot>    SharedPtr;

        private:

            typedef boost::variate_generator<boost::mt19937 &, boost::random::uniform_01<> >                uniform_variate_generator_t;
            typedef boost::variate_generator<boost::mt19937 &, boost::random::normal_distribution<> >       normal_variate_generator_t;
            typedef boost::variate_generator<boost::mt19937 &, boost::random::gamma_distribution<> >        gamma_variate_generator_t;
            typedef boost::variate_generator<boost::mt19937 &, boost::random::uniform_int_distribution<> >  uniform_int_generator_t;
            typedef boost::variate_generator<boost::mt19937 &, boost::random::binomial_distribution<> >     binomial_generator_t;
            typedef boost::variate_generator<boost::mt19937 &, boost::random::poisson_distribution<> >      poisson_generator_t;
            typedef boost::variate_generator<boost::mt19937 &, boost::random::exponential_distribution<> >  exponential_generator_t;
            typedef boost::variate_generator<boost::mt19937 &, boost::random::discrete_distribution<> >     discrete_generator_t;

            unsigned                                        _seed;
            boost::mt19937                                  _generator;
            std::shared_ptr<uniform_variate_generator_t>    _uniform_variate_generator;
            std::shared_ptr<normal_variate_generator_t>     _normal_variate_generator;
            std::shared_ptr<gamma_variate_generator_t>      _gamma_variate_generator;
            std::shared_ptr<uniform_int_generator_t>        _uniform_int_generator;
            std::shared_ptr<binomial_generator_t>           _binomial_generator;
            std::shared_ptr<poisson_generator_t>            _poisson_generator;
            std::shared_ptr<exponential_generator_t>        _exponential_generator;
            std::shared_ptr<discrete_generator_t>           _discrete_generator;

            double                                          _gamma_shape;
            int                                             _low;
            int                                             _high;
            double                                          _binom_p;
            int                                             _binom_n;
            double                                          _poisson_lambda;
            double                                          _exponential_lambda;
            std::vector<double>                             _discrete_weights;
    };


#endif //lot_H