---
title: "Pendle PT and YT Tokens"
date: 2026-12-01
permalink: /posts/2026/12/pendle-pt-yt
tags:
  - DeFi
  - Pendle
  - fixed income
  - interest rate swaps
  - yield tokenisation
---

Anyone familiar with DeFi is likely to know about yield-bearing tokens. For example, staked ETH enables its holder to earn yield from protocol issuance and transaction fees. While one could be happy simply holding staked ETH to earn a yield, builders in the DeFi space, much like those in the "traditional" finance world, have found ways to restructure such assets, unlocking uses beyond simply extracting yield.

In particular, a yield-bearing token can be cut into two "assets": a claim on the principal at a fixed date, and a claim on everything the token earns until then. Pendle is a market for those assets. The idea of this post is to walk through my own understanding of how the platform works, along with some analogies from the pre-existing finance world.

<!--more-->

### What is Pendle?

Pendle wraps a yield-bearing asset in a standardised wrapper (SY) and splits each unit into two tokens:

- **PT, the principal token**, redeems for one unit of the underlying accounting asset at expiry. It trades at a discount and is essentially a [zero-coupon bond](https://en.wikipedia.org/wiki/Zero-coupon_bond).
- **YT, the yield token**, receives everything the underlying accrues until expiry: interest, staking rewards and, for some assets, points. It is worth nothing at expiry.

Minting turns one unit of the asset into one PT plus one YT, and redeeming reverses it, so in units of the accounting asset

<div class="math">\[ P_{PT} + P_{YT} = 1. \]</div>

A clean example of this is staked ether. stETH earns a variable yield driven by two unpredictable factors: consensus-layer rewards (which shift with the active validator set) and priority fees plus MEV (which fluctuate with network activity). By splitting stETH into Principal Tokens (PT) and Yield Tokens (YT), a buyer can acquire PT to lock in a fixed return until maturity while passing the variable yield exposure to the YT holder, a structure analogous to a fixed-for-floating interest rate swap in traditional finance.

Think of it like splitting an apple tree for one year. You sell the tree itself (PT) at a discount—say, \\$95 today for a tree guaranteed to be worth \\$100 next year, giving the buyer a predictable, fixed return. Meanwhile, you sell the rights to this year’s harvest (YT) for \\$5 to someone willing to bet on the weather: if it’s a bumper crop, they profit; if it’s a drought, their claim expires worthless.

Several traditional instruments map onto this:

**Mortgage IO/PO strips.** A pass-through mortgage security can be stripped into a principal-only (PO) and an interest-only (IO) piece, and PO + IO = pass-through is the same parity as PT + YT = 1 (Marcus and Kling 1987). The IO strip shares YT's awkward properties: it is a wasting asset, its cash flows are uncertain in both size and duration (prepayment speed there, validator rewards here), and it is far more volatile than its counterpart.

**Interest-rate swaps.** Buying PT is receiving fixed. The implied APY is the par swap rate: the fixed rate that sets the present value of the fixed leg equal to that of the floating leg (Tuckman and Serrat 2022).

**Dividend strips.** YT on stETH is economically a dividend strip: the payout stream without the principal. Dividend strips have a liquid traded analogue in index dividend futures, and an asset-pricing literature on their term structure. The early work had to back strip prices out of index options through put–call parity, because the strips were not directly observable (van Binsbergen, Brandt and Koijen 2012). On Pendle the strip *is* the traded object.

| Pendle | Mortgage strips | Swaps | Equity |
|---|---|---|---|
| PT | PO strip | Fixed leg | Ex-dividend claim |
| YT | IO strip | Floating leg | Dividend strip |
| Implied APY | — | Par swap rate | Dividend yield implied by strips |
| PT + YT = 1 | PO + IO = pass-through | Fixed = floating at par | Price = strips + residual |

*Pendle's pieces and their traditional analogues.*

### Two examples

Here I look at two Pendle markets that illustrate different aspects of the platform: Pendle's Ethereum wstETH market, listed on 5 April 2023 and expired on 25 December 2025 (994 days), and its USDe market, listed on 12 August 2025 and expired on 27 November 2025 (106 days). Both have expired, so each is seen all the way to redemption.

#### Data notes

All data come from a Pendle API snapshot taken on 29 November 2026, covering the Ethereum markets wstETH `0xc374…a3b2` and USDe `0x4eaa…b869`. Every number in this post is computed from that snapshot; the code and data are in the [project repository](https://github.com/teleach/pendle-pt-yt-analysis).

Three cleaning decisions apply throughout. The API quotes every price in dollars, so PT and YT are first divided by the price of the asset PT redeems into: stETH for the wstETH market, USDe for USDe. That removes ether's price from the wstETH charts, making them easier to interpret. Second, on its launch day the USDe pool held \\$0.10, so the API's fee-based APY fields divide by almost nothing and report 2,673,086,703%; any day with pool liquidity below \\$1,000 is dropped, which removes 1 USDe observation and 0 wstETH observations. Third, implied APY annualises the PT discount over the time left, so in the final days a one-tick move becomes an enormous annual rate. APY series stop 3 days before expiry.

| date       | tvl   | baseApy        |
|:-----------|:------|:---------------|
| 2025-08-12 | \\$0.10 | 2,673,086,703% |

*Observations removed by the liquidity floor.*

#### stETH: A fixed-for-floating rate swap

On the wstETH market the floating leg is real. Over its life the underlying staking yield averaged 3.37% and ranged from 2.5% to 7.3%. Implied APY opened at 5.4% and finished at 3.0%, tracking the underlying closely: the spread between them averaged 6bp, and implied sat above underlying on 59% of days. That is what a fixed-for-floating market should look like. The fixed rate is a forecast of the floating one, plus or minus a small premium that changes sign.

#### USDe: Money for nothing?

USDe sitting in a wallet pays nothing, and the API puts its underlying yield at 0.0% throughout. Yet its PT was priced to return 12.6% a year when the market opened, and 6.5% a few days before expiry. With no floating leg, the whole PT discount is the price of something else. This appears to be the points the underlying accrues, and whatever airdrop or rewards they eventually turn into: purely speculative, and, unlike the example above, almost impossible to price accurrately without some inside information on the airdrops.

These phenomena are shown in the two charts below.

![Implied vs underlying APY over each market's life.](/images/posts/pendle-pt-yt/implied-apy.svg)
*Implied vs underlying APY over each market's life.*

![Pool liquidity (TVL in the AMM).](/images/posts/pendle-pt-yt/pool-liquidity.svg)
*Pool liquidity (TVL in the AMM).*

Pool liquidity on wstETH rose from \\$3.5m to a peak of \\$72.6m on 8 August 2025. USDe rose from \\$5.0m to \\$29.7m on 26 September 2025, in a market that lived a tenth as long.

![PT and YT prices in the accounting asset.](/images/posts/pendle-pt-yt/pt-yt-prices.svg)
*PT and YT prices in the accounting asset.*

The price paths are as one would expect: wstETH PT pulls towards 1 and YT decays towards 0, while USDe PT runs from 0.9663 to 0.9998 and YT from 0.0337 to 0.000172.

#### The breakeven airdrop

How much does YT have to pay out, beyond the ordinary yield, for buying it to be a fair deal? A YT buyer pays a price today and gets two things back by expiry:

1. the ordinary yield on the underlying, such as stETH staking rewards, and
2. anything extra, such as points that later turn into an airdrop.

The YT price is observed, and the first part can be estimated from the yield the asset has actually been earning. Whatever is left over is what the market is implicitly paying for the second part:

> **Breakeven airdrop = YT price − value of the expected ordinary yield**

If you expect the extra payout to be worth more than that, YT is cheap. If less, YT is expensive and PT's fixed rate is the better buy.

Inflation-linked bonds have a similar feature. There, the nominal yield minus the real yield is *breakeven inflation*: the inflation rate at which both bonds do equally well (Gürkaynak, Sack and Wright 2010). Here, implied APY minus underlying APY plays the same role. The chart below uses the trailing underlying yield as the forecast of ordinary yield and discounts at the rate implied by PT; the formula is in the pricing-model section.

![Breakeven airdrop to expiry, with the discount rate read off PT. Grey band: that rate moved 100bp either way.](/images/posts/pendle-pt-yt/breakeven-airdrop.svg)
*Breakeven airdrop to expiry, with the discount rate read off PT. Grey band: that rate moved 100bp either way.*

On USDe, which pays no yield, the whole YT price is a bet on airdrops: at launch the airdrop had to be worth 3.48% of notional by expiry (PT's 12.6% implied yield restated as a lump sum), and this decayed towards zero as expiry approached. On stETH, where as far as I am aware there was no substantial airdrop, expected staking rewards explain most of the YT price and the leftover is small (median 0.14%); it even turned negative, reaching -9.54% on 13 May 2023, when the trailing staking yield spiked to 7.3% but the market, not expecting it to last, kept pricing 3.6%.

### Arbitrage

PT + YT should always be worth one unit of the underlying, because anyone can mint the pair from the underlying or redeem it back. If the pair trades above par, you mint and sell both tokens; if below, you buy both and redeem. The only question is whether the gap is ever big enough to pay for the trade.

**A worked example.** Take \\$10k on the wstETH market, with the pair trading above par. Minting PT + YT and selling both tokens loses \\$22.51 to price impact and swap fees, and gas costs about \\$13.77 (at an assumed 10 gwei, with ETH at \\$1,651).[^1] That is \\$36.28 in all, so the pair has to trade more than 36bp above par before the trade makes money. The reverse trade costs 32bp. Over the market's life, the pair was further from par than that in only 2 of the 205 hours in which both tokens traded.

[^1]: Costs come from Pendle's routing quotes on the nearest live maturity at 29 November 2026. No gas price was recorded with the snapshot, so gas is an assumption. Redemption cannot be quoted, so its gas is left out of the reverse trade.

![PT + YT deviation from par in the accounting asset. Dashed: round-trip cost at the smallest size and the middle assumed gas price (USDe: lower bounds).](/images/posts/pendle-pt-yt/parity-deviation.svg)
*PT + YT deviation from par in the accounting asset. Dashed: round-trip cost at the smallest size and the middle assumed gas price (USDe: lower bounds).*

So parity is not a free lunch waiting to be picked up. The deviations you see are the market's **arbitrage band**: the range in which the price can drift without anyone being paid to fix it, and almost every hour sits inside it. The band is wider on USDe (≥97bp one way, against 36bp on wstETH), costs rise steeply with trade size because the YT side is thin, and at \\$1m some legs cannot be filled at all. Two things can make the gap look larger than it is: measuring against dollars instead of the underlying (on USDe this just picks up the dollar peg), and comparing prices that were last traded at different times. Both are corrected here.

### Pricing model

Pendle prices with discrete annual compounding over a 365-day year (Pendle documentation).[^2] The model builds up from no-arbitrage in four steps.

[^2]: Pendle defines effective implied APY as $$x^{365/d} - 1$$, where $$x$$ is the PT received per unit of the accounting asset and $$d$$ is the days to expiry. Recomputing it from PT and YT prices reproduces the API's implied APY to a median of 0.002bp on wstETH and 0.045bp on USDe, provided the API's timestamps are read as the start of each period.

**1. PT is a discount factor, quoted directly.**

<div class="math">\[ P(0,T) = \frac{1}{(1+r)^T} \]</div>

In most fixed-income markets discount factors are bootstrapped from coupon bonds (Tuckman and Serrat 2022). Here the market quotes one directly: PT *is* $$P(0,T)$$, and $$r$$ is the implied APY.

**2. Implied APY is a par swap rate.** Holding PT receives a fixed amount at $$T$$; holding YT receives the floating accrual. Setting the present value of the fixed leg equal to that of the floating leg and solving for the fixed rate gives the par swap rate, which is why implied APY is better read as a swap rate than as a bond yield. With Pendle's fee $$f$$ on YT yield,[^3] an expected underlying yield $$y$$ and an airdrop worth $$a$$ at expiry per unit of notional:

[^3]: 5% according to Pendle's fees page, which says the fee applies to points as well as yield. Pendle's points-trading page quotes 3%. Here $$a$$ is the airdrop net of the fee.

<div class="math">\[ YT = \frac{\big((1+y)^T - 1\big)(1-f)}{(1+r)^T} + \frac{a}{(1+r)^T} \]</div>

**3. IO/PO valuation is the template for the yield leg.** Mortgage IO strips are valued with a model of how prepayments respond to interest rates, which is why IO and PO prices are so sensitive to prepayment behaviour (Marcus and Kling 1987). The Pendle analogue is Monte Carlo over yield paths, with YT worth the risk-neutral expectation of the integrated yield, discounted. That is the right framework for stETH, where the yield genuinely is stochastic. The closed form above replaces the integral with a constant expected yield $$y$$.

The honest limitation is the one that separates this from options. With options you can compare implied with realised volatility every day and estimate a risk premium from thousands of observations. Here the realised airdrop is a single, undated draw per market, observable only after expiry, and only for programmes that actually ship a token. Survivorship bias is severe: programmes that never pay out drop from view. Implied is observable and tradeable; realised is not estimable in advance.

### Volatility

How risky is each token on its own? The chart shows, for each market, how much the PT and YT prices moved from one day to the next, as a percentage of their own price. A narrow histogram means calm days; a wide one means large swings. Each panel's title gives the annualised volatility, the standard measure of how much a price swings over a year.

![Distribution of daily log returns in the accounting asset, 1st–99th percentile. Volatility in the titles uses every day. Note the different horizontal scales.](/images/posts/pendle-pt-yt/return-distributions.svg)
*Distribution of daily log returns in the accounting asset, 1st–99th percentile. Volatility in the titles uses every day. Note the different horizontal scales.*

YT is far more volatile than PT: 93% against 5.5% a year on wstETH (17×), and 183% against 1.8% on USDe (101×). This is not because YT carries a different kind of risk. PT and YT always add up to one unit, so whatever one gains the other loses, and their daily price moves are the same size. What differs is the price each move is measured against. At the start of the wstETH market PT cost 0.8660 stETH and YT 0.1340, so a typical daily move of 0.0026 stETH was 0.3% of PT's price but 2.0% of YT's. YT is in effect a leveraged bet on the same price change, and the leverage grows as YT's price shrinks towards expiry. This is the IO strip again: a small, wasting claim whose value swings far more than its counterpart's.[^4]

[^4]: In the API's price history YT is priced as one unit minus PT, so the two daily moves are identical by construction (26.43bp of notional a day on wstETH, 9.26bp on USDe). The volatility ratio is dominated by the final weeks, when YT is worth a fraction of a cent and small price moves become very large returns. USDe's shorter life puts more of its sample in that regime.

### What you can actually do here

- **Arbitrage**, subject to the band measured above.
- **Airdrop speculation.** Buy YT if your estimate of the airdrop exceeds the breakeven, PT if it falls below.
- **Fixed income.** Lock a fixed rate on an asset whose yield you do not want to forecast.
- **Liquidity provision.** Earn swap fees and PENDLE incentives, with a different risk profile from either token. Much of the capital in these markets sits here.
- **Hedging by yield producers.** A validator or protocol with variable staking revenue can sell YT to lock in its income. That answers the question of who is on the other side, and closes the swap story.
- **PT as collateral.** Fixed-rate borrowing against PT in money markets.
- **Leveraged yield views.** YT gives large yield exposure per dollar for a directional view on staking rates; the volatility section shows the cost.
- **Basis trades.** PT yield against the equivalent CeFi funding rate or T-bill.

### References

- Gürkaynak, R. S., Sack, B. and Wright, J. H. (2010). "The TIPS Yield Curve and Inflation Compensation." *American Economic Journal: Macroeconomics* 2(1), 70–92.
- Marcus, A. J. and Kling, A. (1987). "Interest-Only/Principal-Only Mortgage-Backed Strips: A Valuation and Risk Analysis." NBER Working Paper 2340. <https://doi.org/10.3386/w2340>
- Pendle documentation. <https://docs.pendle.finance/>
- Tuckman, B. and Serrat, A. (2022). *Fixed Income Securities: Tools for Today's Markets*, 4th ed. Wiley.
- van Binsbergen, J., Brandt, M. and Koijen, R. (2012). "On the Timing and Pricing of Dividends." *American Economic Review* 102(4), 1596–1618.

<script src="https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-chtml.js" async></script>
