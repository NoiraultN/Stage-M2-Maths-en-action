#include "lot.h"

#include <ctime>
#include <memory>
#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_real.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/gamma_distribution.hpp>
#include <boost/random/variate_generator.hpp>
#include <boost/random/binomial_distribution.hpp>
#include <boost/random/poisson_distribution.hpp>
#include <boost/random/exponential_distribution.hpp>
#include <boost/random/discrete_distribution.hpp>


Lot::Lot() : _seed(0), _gamma_shape(1.0), _low(0), _high(100), _binom_n(100), _binom_p(0.5), _poisson_lambda(1), _exponential_lambda(1), _discrete_weights(0) {
        _generator.seed(static_cast<unsigned int>(std::time(0)));
        _uniform_variate_generator = std::shared_ptr<uniform_variate_generator_t>(new uniform_variate_generator_t(_generator, boost::random::uniform_01<>()));
        _normal_variate_generator = std::shared_ptr<normal_variate_generator_t>(new normal_variate_generator_t(_generator, boost::random::normal_distribution<>()));
        _gamma_variate_generator = std::shared_ptr<gamma_variate_generator_t>(new gamma_variate_generator_t(_generator, boost::random::gamma_distribution<>(_gamma_shape)));
        _uniform_int_generator = std::shared_ptr<uniform_int_generator_t>(new uniform_int_generator_t(_generator, boost::random::uniform_int_distribution<>(_low, _high)));
        _binomial_generator = std::shared_ptr<binomial_generator_t>(new binomial_generator_t(_generator, boost::random::binomial_distribution<>(_binom_n, _binom_p)));
        _poisson_generator = std::shared_ptr<poisson_generator_t>(new poisson_generator_t(_generator, boost::random::poisson_distribution<>(_poisson_lambda)));
        _exponential_generator = std::shared_ptr<exponential_generator_t>(new exponential_generator_t(_generator, boost::random::exponential_distribution<>(_exponential_lambda)));
        _discrete_generator = std::shared_ptr<discrete_generator_t>(new discrete_generator_t(_generator, boost::random::discrete_distribution<>(_discrete_weights)));
    }

Lot::~Lot() {
    _uniform_variate_generator.reset();
    _normal_variate_generator.reset();
    _gamma_variate_generator.reset();
    _uniform_int_generator.reset();
    _binomial_generator.reset();
    _poisson_generator.reset();
    _exponential_generator.reset();
    _discrete_generator.reset();
}

void Lot::setSeed(unsigned seed) {
    _seed = seed;
    _generator.seed(_seed > 0 ? _seed : static_cast<unsigned int>(std::time(0)));
}

double Lot::uniform() {
    double u = (*_uniform_variate_generator)();
    while (u <= 0.0)
        u = (*_uniform_variate_generator)();
    return u;
}

double Lot::logUniform() {
    double u = (*_uniform_variate_generator)();
    while (u <= 0.0)
        u = (*_uniform_variate_generator)();
    return std::log(u);
}

double Lot::normal() {
    return (*_normal_variate_generator)();
}

double Lot::gamma(double shape, double scale) {
    assert(shape > 0.0);
    assert(scale > 0.0);
    if (shape != _gamma_shape) {
        _gamma_shape = shape;
        _gamma_variate_generator.reset(new gamma_variate_generator_t(_generator, boost::random::gamma_distribution<>(_gamma_shape,1)));
    }
    double deviate = (*_gamma_variate_generator)();
    return scale*deviate;
}

int Lot::randint(int low, int high) {
    if (low != _low || high != _high) {
        _low  = low;
        _high = high;
        _uniform_int_generator.reset(new uniform_int_generator_t(_generator, boost::random::uniform_int_distribution<>(_low,_high)));
    }
    return (*_uniform_int_generator)();
}

int Lot::binomial(int n, double p)
{
    if (n != _binom_n || p != _binom_p) {
        _binom_n  = n;
        _binom_p = p;
        _binomial_generator.reset(new binomial_generator_t(_generator, boost::random::binomial_distribution<>(_binom_n,_binom_p)));
    }
    return (*_binomial_generator)();
}

int Lot::poisson(double lambda)
{
    if (lambda != _poisson_lambda) {
        _poisson_lambda = lambda;
        _poisson_generator.reset(new poisson_generator_t(_generator, boost::random::poisson_distribution<>(_poisson_lambda)));
    }
    return (*_poisson_generator)();
}

double Lot::exponential(double lambda)
{
    if (lambda != _exponential_lambda)
    {
        _exponential_lambda = lambda;
        _exponential_generator.reset(new exponential_generator_t(_generator, boost::random::exponential_distribution<>(_exponential_lambda)));
    }
    return (*_exponential_generator)();
}

int Lot::discrete(std::vector<double> weights) {
    if (weights != _discrete_weights) {
        _discrete_weights = weights;
        _discrete_generator.reset(new discrete_generator_t(_generator,boost::random::discrete_distribution<>(_discrete_weights)));
    }
    return (*_discrete_generator)();
}
