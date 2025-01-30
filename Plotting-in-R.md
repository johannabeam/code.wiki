I'm trying to be better about making reproducible plots in R that actually _look nice_!

### Making nice looking structure plots in R
This will be using ggplot2 mostly.

Read in the data. Mine is in two different csvs.

```
admixk2 <- read.csv("admix_k2.csv")
location <- read.csv("sorted_pops.csv")

# Order the sheet by location (the location sheet has all the samples organized into state groups)

# Combine them, adding in the location names and single names per population (instead of each individual having a name)
admixk2_with_location <- merge(admixk2, location[, c("BGP_ID", "Location", "Single_name")], by = "BGP_ID") 

# Order the sheet by location (the location sheet has all the samples organized into state groups)
admixk2 <- admixk2_with_location[order(match(admixk2_with_location$BGP_ID, location$BGP_ID)), ]

# Make a new datasheet that is a little better formatted. cols are the two proportion columns from pcangsd.
data_long <- admixk2 %>%
  pivot_longer(cols = c(pop1, pop2), names_to = "Population", values_to = "Proportion")

# Change the BGP_IDs to factors to make sure ggplot doesn't rearrange them.
data_long$BGP_ID <- factor(data_long$BGP_ID, levels = admixk2$BGP_ID)

# Input your custom colors for the plot
custom_colors <- c("pop1" = "#5aae61", "pop2" = "#004488")

# Now make all the populations (or states) as factors so that ggplot doesn't try to rearrange them.
data_long$State <-factor(data_long$State, levels=c("BC","MT","CA","OR","NV","AZ","UT","WY","NM","MX","ND","SD","CO","NE","W. KS", "Contact Zone","E. KS","TX","LA","OK","MO","IN","AL","KY","MI","TN","PA","NY","MD"))

```
Now we can actually make the plot now that all the data is arranged. I am writing all of these to names (K2) to later combine them into one big figure!

```
K2 <- ggplot(data_long, aes(x = BGP_ID, y = Proportion, fill = Population)) +
  geom_bar(stat = "identity",position = "stack", width = 1) +
  labs(x = "Locations", y = "Admixture Proportion", fill = "Population", title = "K=2") +
  scale_fill_manual(values = custom_colors) + 
  theme_minimal() +
  scale_x_discrete(labels = NULL, expand = c(0,0)) + 
  scale_y_continuous(expand = c(0,0)) +
  facet_grid(~ State, space="free_x", scales="free_x", switch="x") +
  theme(
    axis.text.x = element_text(angle = 18, hjust = 1),  # this actually doesn't do anything so maybe get rid of it?
    axis.ticks.x = element_blank(),  # Remove tick marks on the x-axis
    axis.line.x = element_blank(),   # Remove the x-axis line
    axis.text.y = element_text(size = 12),
    axis.title.x = element_text(size = 24),  # Optional: Adjust x-axis title font size to be BIG
    axis.title.y = element_text(size = 24),  # Optional: Adjust y-axis title font size to be BIG
    panel.grid.major.x = element_blank(),  # Remove major grid lines on x-axis
    panel.grid.minor.x = element_blank(),
    legend.position = "none", # To get rid of the legend because it looks gross.
    plot.title = element_text(hjust = 0.5, size = 24), # Make title larger
    strip.placement = "outside", # THIS is where the magic happens and your state/location labels get added to the bottom of the plot.
    strip.background = element_rect(fill=NA,colour="grey50"),
    panel.spacing=unit(0,"cm"))
# Print the plot!
K2
```