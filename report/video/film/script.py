"""
The words of the film: who speaks, what the picture does after each press of the arrow key, and what to say then.

Four parts, one speaker each, about five minutes per part. One entry per scene: name, speaker,
title, the steps, and a note for questions. A step is (what appears, what to say). The first step
of a scene starts with the arrow key as well, so there is one press per step. `cinema.py` takes the
time that the sea has to keep moving from the number of words.
"""
WORDS_PER_MINUTE = 135
AUTHORS = "Simone Martinecz, Titouan Bregnard, Elia Aeberhard, Ali Elborady"

PARTS = {                                                          # speaker: title of the part
    "Simone": "From a storm to a network",
    "Titouan": "Who sends the swell?",
    "Elia": "The whole ocean, and how sure we are",
    "Ali": "The coast that does not fit, and what we can trust",
}

SCRIPT = [
    # ------------------------------------------------------------ Simone
    ("storm", "Simone", "A storm and its swell", [
        ("The film opens from black. The storm grows and stops on 11 July.",
         "On 11 July 2022, in the southern winter, a storm in the Southern Ocean raises waves of 14 metres."),
        ("The storm fades. Two arrows run, and the first one reaches Hawaii.",
         "The storm fades, but its waves travel on as swell, long and regular waves that can cross an ocean. After five days, they reach the south side of Hawaii, about 8,000 kilometres away."),
        ("The second arrow reaches California.",
         "After eight days, they also reach California. That is about 10,500 kilometres from the storm."),
    ], "The arrows follow the shortest path. They start with the storm and arrive when the swell arrives in ERA5. In between they run at a steady speed."),
    ("title", "Simone", "Where do the waves come from?", [
        ("The title.",
         "A surfer on the beach sees the wave, but not the storm. So we ask: which parts of the ocean send swell to a given coast? And can a network find them?"),
        ("The subtitle and our names.",
         "Since the 1960s, we know that swell can cross the equator. Networks have been built for rainfall, but we found none for swell. So we built one."),
    ], ""),
    ("nodes", "Simone", "4,136 cells become the nodes", [
        ("The sea runs through twelve days. ERA5.",
         "Our data is ERA5, a weather model that is corrected with observations. We take the height, period and direction of the swell every six hours, from 2005 to 2025."),
        ("The sea splits into cells.",
         "We divide the Pacific into cells of two degrees, about 220 kilometres wide at the equator."),
        ("Land, sea ice and the Atlantic side go. The nodes appear.",
         "We remove the land, the seasonal sea ice and the Atlantic side. 4,136 cells are left. These are the nodes of our network."),
        ("Twelve yellow buoys appear.",
         "The buoys are not in the network. We keep them for a fair test."),
    ], ""),
    ("event", "Simone", "When does large swell arrive?", [
        ("The camera goes to cell A.",
         "To link the nodes, we first need events. When does large swell arrive at a cell?"),
        ("The swell of one month draws itself.",
         "This is the swell height at one cell in the North Pacific, in January 2016. It goes up and down, as one swell after the other passes the cell."),
        ("The dashed line. The part above it turns orange.",
         "The dashed line marks the highest five per cent for this cell and this month."),
        ("The blue bar of the period, then four events.",
         "The period must also be at least ten seconds. Each time the swell passes the line, we keep one event, at the peak."),
        ("1.4 million events.",
         "Over all cells and 21 years, this gives 1.4 million events."),
    ], ""),
    ("edge", "Simone", "Does B follow A?", [
        ("The camera goes back. Cell A and Hawaii.",
         "Now take two cells. A lies north-west of Hawaii, and B is Hawaii. Does B follow A?"),
        ("Swell runs from A to B, four times.",
         "After large swell at A, large swell often follows at B. Here it takes 30, 36, 36 and 42 hours."),
        ("The bars of all delays. 42 hours turns blue.",
         "We count this for every delay up to 14 days, over all 21 years. Around 42 hours there are the most matches, 85. That is the travel time of this pair."),
        ("The weight q.",
         "The edge gets a weight, q. It is this count, divided by the number of events at both cells. It says how reliably B follows A."),
    ], "The events, the delays and the counts are real. Only the place of the pulse on the map between A and B is drawn. The count adds the delay before and after the most common one. We divide by the square root of the product of the two numbers of events. The chart shows the first ten days."),
    ("chance", "Simone", "Or is it chance?", [
        ("The question.",
         "But two cells can also match by chance, because both have their storms in winter."),
        ("The events of B slide by whole years. Grey dots fall.",
         "So we shift the events at B by whole years. January stays January, but the storms no longer belong together. The 20 grey dots show how well the two cells match by chance alone."),
        ("The blue dot falls.",
         "The real value lies far above them."),
        ("16 million pairs, then 2.2 million.",
         "We test almost 16 million pairs, and 2.2 million pass. By chance alone it would be about 16,000."),
    ], ""),
    ("filters", "Simone", "Is it really swell?", [
        ("Back to the whole Pacific.",
         "A match is still not swell. So three filters test it against physics."),
        ("Link 1 fails.",
         "First, speed. This link covers 2,300 kilometres in 12 hours. No swell is that fast. More likely, one large storm touched both cells."),
        ("Link 2 fails.",
         "Second, land. No swell crosses the South Island of New Zealand."),
        ("Link 3 fails.",
         "Third, direction. The swell at the target has to come from the side of the source."),
        ("The network appears.",
         "What remains is our network. It has 4,136 nodes and 1.28 million edges, each with a direction and a weight."),
    ], "The three links are real links of the data, and each of them fails exactly one filter. The last picture shows 2,600 of the 1,277,739 edges, drawn at random."),
    ("sources", "Simone", "Where does the swell start?", [
        ("322 edges.",
         "The network is dense. A cell sends swell to 322 others on average. That is its out-degree."),
        ("The cell with the most edges, and all its targets.",
         "But it has no hubs. The largest out-degree is only 3.6 times the mean, because no cell can send swell everywhere."),
        ("The map of the out-strength.",
         "The out-strength adds up the weights of all edges that leave a cell. It marks the sources."),
        ("The border around the strongest sources.",
         "The strongest five per cent all lie in the south, around 45 degrees. A second region lies in the North Pacific."),
    ], "The cell with the largest out-degree lies at 54° S, 150° W and has 1,163 outgoing edges."),
    ("sinks", "Simone", "Where does it arrive?", [
        ("The sources send out their edges. The map of the in-strength appears.",
         "Now we follow the edges to their targets. The in-strength adds up what a cell receives. It marks the sinks. They lie in the eastern tropics."),
        ("The border around the strongest sinks. 46%.",
         "46 per cent of the edges run from the mid-latitudes into the tropics, and only 0.4 per cent the other way. Titouan now checks what this means."),
    ], "The film shows 700 of the 1,277,739 edges, drawn at random. The time an edge needs is its travel time in the network."),
    # ------------------------------------------------------------ Titouan
    ("against", "Titouan", "Swell, or only the shape of the map?", [
        ("The question.",
         "Is this about swell, or only the shape of the map? Near places are always linked more often. To find out, we need a null model."),
        ("Two maps draw their edges.",
         "On the left is our network. On the right is a random network that keeps the distances and forgets the directions."),
        ("Towards the equator: 88 and 64%.",
         "There, 64 per cent of the edges point towards the equator. In our network it is 88."),
        ("Towards the east: 84 and 50%.",
         "To the east, it is 50 against 84."),
        ("With a reverse edge: 2 and 24%.",
         "And swell rarely runs both ways. Two per cent of our edges have a reverse edge, against 24. This is the reciprocity."),
        ("Clustering: 0.29 and 0.22.",
         "The clustering, in contrast, is mostly geography."),
        ("The first answer.",
         "So our first answer: swell runs from the storm belts towards the equator and to the east, and this is more than the shape of the map."),
    ], "Each map shows 700 edges, drawn at random. The numbers are for all edges. The clustering is the share of closed triangles around a cell, without the directions."),
    ("richer", "Titouan", "What if the random network knows more?", [
        ("One source cell in the south.",
         "What if the random network knows more? I built some that keep one more property at a time. Here is one source cell."),
        ("Distance: 30%.",
         "With the distances alone, it finds 30 per cent of all our edges."),
        ("Direction: 47%.",
         "With the compass directions, 47 per cent."),
        ("Latitude band: 55%.",
         "With the latitude as well, 55 per cent."),
        ("The real targets.",
         "These are the real targets of this cell. So a few averages describe about half of the network."),
    ], "The map shows one source cell at 46° S and the chance of an edge to every other cell. The percentages are for the whole network."),
    ("arrows", "Titouan", "The buoys decide", [
        ("Two maps with the buoys.",
         "Which network is better? Our own would always win on its own edges. The buoys can decide, because they built none of the networks."),
        ("Left: 28 of 28.",
         "Every white arrow is an edge that joins two buoys. In our network there are 28, and all 28 point the way the buoys show."),
        ("Right: 26 of 32.",
         "In the best random network, it is 81 per cent. A first trial had already shown me this result, so I don’t call it a prediction."),
    ], "The map on the right shows one of the 20 random networks. It has 32 edges between two buoys, and 26 of them are right, which is 81%. The mean of the 20 networks is also 81%."),
    ("hawaii", "Titouan", "Who sends the swell of Hawaii?", [
        ("Hawaii on the dark sea.",
         "Now one coast at a time. Its sources are the cells with a direct edge to it."),
        ("The sources light up, and their swell runs to Hawaii.",
         "A cell lights up when its swell leaves. The north shore of Hawaii has 247 sources. Most lie to the north-west and north, and all of them within four days."),
    ], "A source lights up when its swell leaves, which is its travel time before the arrival. The place of the swell on the way is only drawn."),
    ("two", "Titouan", "California and Chile", [
        ("The same for California and central Chile.",
         "California has 275 sources, to the north-west and west. Central Chile has 405, mostly to the south-west. On its main side, almost every cell within reach is a source."),
        ("The second answer.",
         "On the far side there are none. So our second answer: the largest swell of a coast comes from one side."),
    ], "One source of California has a travel time of 8.75 days, longer than the timeline. It is lit from the start."),
    ("again", "Titouan", "Where is our storm?", [
        ("Back to the storm of July 2022.",
         "But where is our storm? In our network, Hawaii has no source south of the equator. Not one."),
        ("The days run again, by wave height.",
         "Here is the wave height again. The swell spreads over the whole ocean, and it gets lower on the way. An edge needs a pattern over many years, and most swell from the south arrives too low to count."),
    ], ""),
    ("period", "Titouan", "The period keeps the storm", [
        ("The same days, by wave period.",
         "Now the same days, coloured by the wave period, the time between two waves. Long waves travel fastest. They form a front that crosses the equator, reaches Hawaii on 16 July and California on 19 July. The height loses the storm on the way. The period does not."),
    ], "The arrows follow the shortest path. They start with the storm and arrive when the swell arrives in ERA5. In between they run at a steady speed."),
    ("far", "Titouan", "Not the highest swell, but the longest", [
        ("The question.",
         "So I defined a second kind of event. Not the highest swell at a coast, but the longest."),
        ("The possible sources light up over 7.5 days.",
         "This is the south side of Hawaii. With the same test against chance, it gets 855 possible sources, and 508 of them lie across the equator."),
        ("The storm of July 2022 and 532 at California.",
         "The place of our storm is one of them. And California goes from none to 532."),
    ], "The map shows the 853 sources that also pass the check of the direction in the next scene, 507 of them across the equator."),
    ("bars", "Titouan", "Does the swell come from the right side?", [
        ("The check of the direction.",
         "Does this swell also come from the right side? At Hawaii 507 of the 508 pass this check, and at California 492 of 532."),
        ("The map turns dark. The first rule, crossed out: 92%.",
         "But a check only counts if it can fail. My first rule was met 92 per cent of the time at Hawaii, with or without an arrival. It tested nothing, so I replaced it."),
        ("Hawaii: 80 and 23%.",
         "The new rule is met at 80 per cent of the arrivals at Hawaii, against 23 per cent at other times."),
        ("California: 69 and 52%.",
         "At California it is 69 against 52, which is weaker."),
        ("The third answer.",
         "Our third answer: the height shows who sends the largest swell. The period shows who sends swell from far away. Elia now looks at the whole ocean."),
    ], "The bars are the medians over the sources across the equator. The swell counts as right when it comes from within 45 degrees of the way to the source."),
    # ------------------------------------------------------------ Elia
    ("basins", "Elia", "Who belongs together?", [
        ("The question.",
         "Are there groups of cells that mainly send swell to each other? In network science, such groups are called communities."),
        ("Five basins appear one after the other.",
         "The Louvain method searches for them. It only sees the edges and their weights, and no map. It finds five groups, each in its own part of the ocean. We call them swell basins."),
        ("77%, and arrows between the basins.",
         "77 per cent of the weight stays inside a basin. The rest runs mostly from the basins in the west and the centre towards the east."),
        ("Two bars: 0.46 and 0.38.",
         "But we have to be careful. The modularity measures how clear such groups are. Without weights, our network reaches 0.46, and the random network already 0.38. So most of this pattern is geography."),
    ], "Louvain with q as weight, best of ten runs, modularity 0.525. The modularity without weights is 0.460 against 0.376. The borders: the adjusted Rand index is 0.83 between two runs and 0.72 between our network and the strict network. A small sixth group with 10 cells is not shown. An arrow is drawn when at least 10% of the weight that a basin sends goes to the other one."),
    ("season", "Elia", "Does the supply change over the year?", [
        ("October to March: 29%.",
         "Does the supply of a coast change over time? We keep these far sources and count their weights again for each half of the year. At the south side of Hawaii, 29 per cent of the long-period supply comes from across the equator from October to March."),
        ("April to September: 70%.",
         "From April to September, in the southern winter, it is 70 per cent. California shows the same, with 28 and 56 per cent."),
        ("The fourth answer.",
         "This is our fourth answer: the far supply follows the season."),
    ], "The two maps show the same sources. Only their weights are counted again, once for each half of the year."),
    ("enso", "Elia", "What about El Niño?", [
        ("The map builds up over 20 years.",
         "What about El Niño? We compare the in-strength of every cell in 20 years with the El Niño index. Every year adds its part to the map. Orange cells go up with the index, and blue cells go down."),
        ("The names of the two regions.",
         "The map as a whole is linked to the index. In El Niño years, swell arrives more reliably in the central tropics and less reliably in the far east."),
        ("Two strong years are marked.",
         "But we chose these tests after a first look at the data, and without 2015/16 and 2023/24 they do not pass. At a single coast, we find no effect that passes our test."),
    ], "A year runs from July to June. For a calmer picture, every cell shows a mean with the cells around it. The tests use the single cells. Every year adds its part to the correlation with the index, and the last picture is the correlation."),
    ("swell", "Elia", "Does more swell arrive with El Niño?", [
        ("The question.",
         "This says how reliably swell arrives, but not how much. So does more swell arrive with El Niño? We checked this without the network."),
        ("Left: the central tropics. Twenty years, one dot after the other. +18%.",
         "Every dot is one year. In the central tropics, the energy of the long swell is 18 per cent higher in El Niño years than in La Niña years."),
        ("The yellow dots of a buoy.",
         "A buoy in this region agrees, without ERA5."),
        ("Right: the far east. Both lines at the same height.",
         "In the far east, we also expected a change, but the energy shows no clear one. And 20 years show a link, not a cause."),
    ], "The energy is the height squared of the single swells of ERA5 with a period of at least 10 seconds, from all directions. Mean of the 6 El Niño years 1.80 m², of the 11 La Niña years 1.53 m². 18% more energy is about 8% more height. Correlation with the index: 0.82 in the centre, 0.14 in the far east, 0.80 at buoy 51004 (17 years). Our rule, fixed before the run, asked for a change in both regions, and only the centre changed. About 65% of the rise comes from the northern half of the compass. In the network and among the far sources, no single coast passes the test."),
    ("times", "Elia", "How good are the travel times?", [
        ("The question.",
         "How good are the travel times of our edges?"),
        ("The 247 sources of Hawaii as dots.",
         "The sources of a coast lie on a line of distance against time, as travelling swell should."),
        ("The two lines.",
         "But the network is 15 to 19 per cent faster than swell of the measured period."),
        ("2.3 and 2.8 days.",
         "From 3,000 kilometres away, swell reaches Hawaii after 2.3 days in the network. The period of the waves gives 2.8."),
    ], "15 to 19% are the values without the edges that fail the check of the period. The chart shows all 247 sources of Hawaii. There it is 20%, because it contains these edges too."),
    ("moving", "Elia", "Why too fast?", [
        ("The question.",
         "Why is the network too fast? One reason is moving storms."),
        ("Left: the storm stays, its swell travels.",
         "Here the storm stays behind and its swell travels from A to B. This is what we want to find."),
        ("Right: the storm itself travels.",
         "Here the storm itself moves from A to B, about as fast as swell. It also gives an event at A and later one at B."),
        ("Two checks: 30% and 10%.",
         "Two checks look for these cases. They flag 30 and 10 per cent of the edges, and our main results hold without them."),
        ("2.3 to 2.8 days.",
         "The other reason is our own choice. We take the most common delay, but some swell arrives later. This explains about half of the gap. So we give a range and not one number."),
    ], "The maps and curves are drawn, not data. The first check flags edges that are more than 20% faster than swell of their peak period (30.2%). The second flags edges whose events at the target mostly had a storm on the spot in the 48 hours before (10.4%)."),
    ("constants", "Elia", "What if we choose other constants?", [
        ("The question.",
         "Our method needs constants, such as the highest five per cent. What if we choose others?"),
        ("Thirteen networks and their number of sources.",
         "We changed them one at a time and built the whole network again. Hawaii then has between 184 and 289 sources."),
        ("The main side of every coast.",
         "But the main side of every coast stays the same, in all 13 networks. Ali now shows the coast that surprised us."),
    ], ""),
    # ------------------------------------------------------------ Ali
    ("australia", "Ali", "One coast does not fit", [
        ("The camera goes to eastern Australia. 23 sources.",
         "One coast does not fit. Eastern Australia has only 23 sources, all within one day."),
        ("Every cell gets the colour of its number of sources.",
         "At the same latitude in the open Tasman Sea, cells have 170 to 230. Does the method fail here?"),
        ("Three white arrows from the south-west.",
         "I looked at the direction of the swell. Offshore, more than half of the events have swell from the south-west, from the storm belt. At the coast, none has. The coast lies in the shelter of Australia and Tasmania."),
        ("About 60 behind New Zealand.",
         "New Zealand shows the same. Behind it, the number of sources drops to about 60. So a source map shows what a coast is open to. Shelter is the most likely explanation. It is not a proof, because our grid shows Tasmania only roughly."),
    ], "The arrows are drawn. The numbers of the sources come from the network, along 34° S."),
    ("rules", "Ali", "Can the map replace the wave data?", [
        ("The question.",
         "Next, a thought experiment. Could we answer our question for a time without wave data, such as one million years ago? Only the map would be left."),
        ("Four rules take cells away.",
         "So we wrote four rules. There is open water between the two cells. The source lies in the storm belts. The target lies closer to the equator, and further east."),
        ("The real sources light up.",
         "Then we tested the rules on today, where we know the answer. They find 87 per cent of the sources of Chile, 71 for California, 66 for Hawaii, and only 17 for eastern Australia, the sheltered coast."),
        ("One million years ago.",
         "So the map works for Chile, works in part for California and Hawaii, and fails for Australia. For one million years ago, the rules would draw almost the same network, because the plates have moved by less than one cell. Nobody could check it. The map alone is not enough."),
    ], "The rules were written with the real network in mind. The plates move about 25 to 150 km in one million years."),
    ("buoys", "Ali", "Can we trust this network?", [
        ("The twelve buoys of the North Pacific.",
         "Can we trust this network? The buoys were not used to build it, so they can test it."),
        ("28 edges draw themselves.",
         "These are the 28 edges between two buoys that Titouan showed. In all 28 cases the second buoy follows the first, as the edge says. In 26, the delay agrees within 12 hours."),
    ], "Two white arrows: the direction is right, but the delay differs by more than 12 hours."),
    ("south", "Ali", "And in the south?", [
        ("The camera goes to eastern Australia. Ten edges.",
         "But our strongest sources lie in the south. So I searched for free wave records there. Off eastern Australia, ten edges join two buoys. Nine have the right direction, and in the tenth both buoys peak at the same time. These edges are short, so this is a weak test of the travel times."),
    ], "The credit of the buoy data has to stay on the picture. It is a condition of the licence."),
    ("untested", "Ali", "The part without a test", [
        ("The whole Pacific. The Southern Ocean turns red.",
         "And for the long paths from the Southern Ocean, we found no free buoy record at all. That part of the network is still untested."),
    ], ""),
    ("answers", "Ali", "Where do the waves come from?", [
        ("Answer 1.",
         "So where do the waves come from? They come from the storm belts and run towards the equator and to the east, and this is more than the shape of the map."),
        ("Answer 2.",
         "The largest swell of a coast comes from one side, and from the nearer storms."),
        ("Answer 3.",
         "The far sources only appear when we look at the period."),
        ("Answer 4.",
         "And this far supply follows the season. In El Niño years, more long swell reaches the central tropics."),
    ], ""),
    ("limits", "Ali", "What a network adds, and where it stops", [
        ("Left: edges become two maps.",
         "What did network science add? The null models told us which patterns belong to the swell and which to the map. And the strength turned more than a million edges into one map of sources and one map of sinks."),
        ("Top right: a chain of edges is crossed out.",
         "Where does it stop? Swell is not passed on from cell to cell. So methods that follow chains of edges, such as betweenness or spreading, do not describe swell here. We tried them, and they are in the report."),
        ("Bottom right: no forecast.",
         "And an edge is a pattern over 21 years. It does not forecast the next wave."),
    ], ""),
    ("last", "Ali", "Back to the storm", [
        ("The last days of the storm. The front reaches California.",
         "On 19 July 2022, the front reached California, about 10,500 kilometres from the storm. Nobody on that beach could see where it came from. But the long period of its waves still carried a trace of the storm."),
        ("Thank you.",
         "Thank you for watching."),
    ], ""),
]
BY_NAME = {s[0]: s for s in SCRIPT}


def count(text):
    return len(text.split())


def seconds(text):
    """How long it takes to say a text."""
    return count(text) / WORDS_PER_MINUTE * 60


if __name__ == "__main__":
    total, presses = {}, 0
    for name, who, _, steps, _ in SCRIPT:
        total[who] = total.get(who, 0) + sum(count(say) for _, say in steps)
        presses += len(steps)
        print(f"{name:10} {who:8} {len(steps)} steps {sum(seconds(say) for _, say in steps):4.0f} s")
    print({k: (v, round(v / WORDS_PER_MINUTE, 1)) for k, v in total.items()}, "minutes in all:", round(sum(total.values()) / WORDS_PER_MINUTE, 1), "presses:", presses)
