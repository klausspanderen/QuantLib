/* -*- mode: c++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */

/*
 Copyright (C) 2025 Klaus Spanderen

 This file is part of QuantLib, a free-software/open-source library
 for financial quantitative analysts and developers - http://quantlib.org/

 QuantLib is free software: you can redistribute it and/or modify it
 under the terms of the QuantLib license.  You should have received a
 copy of the license along with this program; if not, please email
 <quantlib-dev@lists.sf.net>. The license is also available online at
 <https://www.quantlib.org/license.shtml>.

 This program is distributed in the hope that it will be useful, but WITHOUT
 ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 FOR A PARTICULAR PURPOSE.  See the license for more details.
*/

#include "toplevelfixture.hpp"
#include "utilities.hpp"

#include <ql/quotes/simplequote.hpp>
#include <ql/termstructures/yield/flatforward.hpp>
#include <ql/time/daycounters/actual365fixed.hpp>
#include <ql/time/daycounters/yearfractiontodate.hpp>
#include <ql/pricingengines/vanilla/analytichestonengine.hpp>
#include <ql/pricingengines/vanilla/exponentialfittinghestonengine.hpp>
#include <ql/pricingengines/vanilla/multiprecisionhestonengine.hpp>

#include <ql/math/integrals/gaussianquadratures.hpp>
#include <ql/math/integrals/gausslaguerrecosinepolynomial.hpp>

#include <boost/multiprecision/gmp.hpp>
#include <boost/multiprecision/mpfr.hpp>
#include <sstream>

using namespace QuantLib;
using namespace boost::unit_test_framework;


BOOST_FIXTURE_TEST_SUITE(QuantLibTests, TopLevelFixture)

BOOST_AUTO_TEST_SUITE(MultiPrecisionHestonEngineTests)


BOOST_AUTO_TEST_CASE(testMultiPrecisionHestonPricing) {
    BOOST_TEST_MESSAGE("Testing mutli-precision Heston engine...");

    const auto dbl2str = [](Real x) -> std::string {
        std::stringstream ss;
        ss << std::setprecision(8) << x;
        return ss.str();
    };

    DayCounter dayCounter = Actual365Fixed();
    Date settlementDate = Settings::instance().evaluationDate();

    const Rate r = 0.0, q = 0.0;
    Handle<YieldTermStructure> riskFreeTS(flatRate(r, dayCounter));
    Handle<YieldTermStructure> dividendTS(flatRate(q, dayCounter));

    ext::shared_ptr<SimpleQuote> s0(ext::make_shared<SimpleQuote>(1));

    const Real kappa = 2.0;
    const Real theta = 1.0;
    const Real sigma = 0.5;
    const Real rho = 0.1;

    // https://financepress.com/2019/02/15/heston-model-reference-prices/
    const std::vector<std::tuple<std::string, Real, Real, Real, Real, Real, Real, Real, Real, Option::Type> > 
        testCases = {
        //{ "1.0", 0.1, 0.0001, 0.0001, 2.0, 3.0, 0.95, 1.0, 1.0, Option::Call},
        { "6.967342290480479490473423204844e-05", 30.0, 0.0001, 0.0001, 0.01, 3.0, 0.95, 1.0, 1.0, Option::Call}
        /*
        { "9.0", 0.1, 0.0001, 0.25, 0.010, 0.0001, 0.95, 10.0, 1.0, Option::Call},
        { "99.0", 0.0025, 0.0001, 1.0, 2.0, 0.0001, 0.95, 100.0, 1.0, Option::Call},
        { "99.0", 0.1, 0.0001, 1.0, 0.01, 0.0001, 0.95, 100, 1, Option::Call},
        { "9.699461553082482498", 10.0, 1.0, 1.0, 2.0, 0.5, 0.1, 10.0, 1.0, Option::Call}
        */
    };
    
    using MP_Real = typename boost::multiprecision::number<boost::multiprecision::mpfr_float_backend<250, boost::multiprecision::allocate_stack>>;
    typedef MultiPrecisionHestonEngine<MP_Real> MultiPrecisonEngineType;

    const ext::shared_ptr<HestonModel> hestonModel =
        ext::make_shared<HestonModel>(
            ext::make_shared<HestonProcess>(
                riskFreeTS, dividendTS, Handle<Quote>(s0), theta, kappa, theta, sigma, rho
            )
        );

    const ext::shared_ptr<MultiPrecisonEngineType> mp_engine
        = ext::make_shared<MultiPrecisonEngineType>(
            hestonModel,
            1e-100,
            MultiPrecisonEngineType::AngledContourShift,
            MultiPrecisonEngineType::BlackScholes2,
            MultiPrecisonEngineType::ExpSinh);
            //MultiPrecisonEngineType::GaussLaguerre);

    const ext::shared_ptr<AnalyticHestonEngine> real_engine =
        ext::make_shared<AnalyticHestonEngine>(
            hestonModel,
            AnalyticHestonEngine::AngledContour,
            //AnalyticHestonEngine::Integration::gaussLobatto(1e-8, 1e-8),
            //AnalyticHestonEngine::Integration::expSinh(0),
            AnalyticHestonEngine::Integration::discreteSimpson(500000),
            //AnalyticHestonEngine::Integration::gaussLaguerre(350),
            1e-40, -0.5
        );
        
        
                
    for (const auto& p: testCases) {
        const MP_Real mpExpected = MP_Real(std::get<0>(p));
        const Real t = std::get<1>(p);
        const Real v0 = std::get<2>(p);
        const Real theta = std::get<3>(p);
        const Real kappa = std::get<4>(p);
        const Real sigma = std::get<5>(p);
        const Real rho = std::get<6>(p);
        const Real F = std::get<7>(p);
        const Real strike = std::get<8>(p);
        const Option::Type optionType = std::get<9>(p);

        s0->setValue(F);

        const Real alphaStar = AnalyticHestonEngine::OptimalAlpha(t, real_engine.get())(strike);
        std::cout << "optimal alpha " << alphaStar << std::endl;        
        
        const auto retVal = mp_engine->calculate(
            optionType,
            dbl2str(F), dbl2str(strike),
            dbl2str(t), dbl2str(r), dbl2str(q),
            dbl2str(v0), dbl2str(kappa), dbl2str(theta), dbl2str(sigma), dbl2str(rho), dbl2str(-0.5)//dbl2str(-0.5)
        );

        const MP_Real result = std::get<0>(retVal);
        const Size fctCalls = std::get<1>(retVal);

        Date exerciseDate = yearFractionToDate(dayCounter, settlementDate, t);
        
        const ext::shared_ptr<Exercise> exercise(
            ext::make_shared<EuropeanExercise>(exerciseDate));

        const ext::shared_ptr<StrikedTypePayoff> payoff =
            ext::make_shared<PlainVanillaPayoff>(optionType, strike);

        VanillaOption option(payoff, exercise);

        Array params = hestonModel->params();
        params[0] = theta;
        params[1] = kappa;
        params[2] = sigma;
        params[3] = rho;
        params[4] = v0;        
        hestonModel->setParams(params);

        option.setPricingEngine(real_engine);
        const Real calculated = option.NPV();
        
        //std::cout <<  t << " " << v0 << " " << theta << " " << kappa << " " 
        //        << sigma << " " << rho << " " << s0->value() << " " << strike << std::endl;
        
        std::cout << std::setprecision(30) << std::scientific
                << mpExpected << " " << result << " "
                << fctCalls << " "
                << calculated << " " << result - calculated << " " 
                << real_engine->numberOfEvaluations() << std::endl;
    }
}

BOOST_AUTO_TEST_CASE(testGaussLaguerreCosineIntegration) {
    BOOST_TEST_MESSAGE("Testing Gauss-Laguerre-Cosine integration...");

    const DayCounter dc = Actual365Fixed();
    const Date today = Date(17, September, 2025);
    const Date maturity = today + Period(2, Years);

    const Time tau = dc.yearFraction(today, maturity);

    const Real fwd = 100;
    const Real vol = 0.01;
    const Real kappa = 0.001;
    const Real theta = 0.04;
    const Real sigma = 0.33147;
    const Real rho = 0.5258519;
    const Rate r = 0;

    const auto ts = Handle<YieldTermStructure>(flatRate(r, dc));
    const auto model = ext::make_shared<HestonModel>(
        ext::make_shared<HestonProcess>(
            ts, ts,
            Handle<Quote>(ext::make_shared<SimpleQuote>(fwd)),
            vol, kappa, theta, sigma, rho
        )
    );

    const auto engine = ext::make_shared<AnalyticHestonEngine>(
        model,
        AnalyticHestonEngine::AndersenPiterbarg,
        AnalyticHestonEngine::Integration::gaussLaguerre(192)
    );

    const auto opt_alpha = ext::make_shared<AnalyticHestonEngine::OptimalAlpha>(tau, engine.get());


}

BOOST_AUTO_TEST_SUITE_END()
BOOST_AUTO_TEST_SUITE_END()
